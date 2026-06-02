# 运行前请确保安装了以下库：
# pip install biopython matplotlib
import tkinter as tk
from tkinter import ttk, messagebox
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from Bio import Entrez, SeqIO, Phylo
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation
from Bio.Align import PairwiseAligner
import threading
import io

# ==========================================
# 1. API 配置与基础设置
# ==========================================
# NCBI 需要邮箱地址来验证 API 请求
Entrez.email = "student_explorer@biopython.org"


# ==========================================
# 工具类 1: 悬浮提示 (ToolTip)
# ==========================================
class ToolTip(object):
    """用于在鼠标悬停时显示文字提示的辅助类"""

    def __init__(self, widget, text='widget info'):
        self.widget = widget
        self.text = text
        self.widget.bind("<Enter>", self.enter)
        self.widget.bind("<Leave>", self.leave)
        self.id = None
        self.tw = None

    def enter(self, event=None):
        self.schedule()

    def leave(self, event=None):
        self.unschedule()
        self.hidetip()

    def schedule(self):
        self.unschedule()
        self.id = self.widget.after(500, self.showtip)

    def unschedule(self):
        id = self.id
        self.id = None
        if id:
            self.widget.after_cancel(id)

    def showtip(self, event=None):
        x, y, cx, cy = self.widget.bbox("insert")
        x += self.widget.winfo_rootx() + 45
        y += self.widget.winfo_rooty() + 10
        self.tw = tk.Toplevel(self.widget)
        self.tw.wm_overrideredirect(True)
        self.tw.wm_geometry("+%d+%d" % (x, y))
        label = tk.Label(self.tw, text=self.text, justify='left',
                         background="#ffffe0", relief='solid', borderwidth=1,
                         font=("Arial", "10", "normal"), padx=5, pady=3)
        label.pack(ipadx=1)

    def hidetip(self):
        tw = self.tw
        self.tw = None
        if tw:
            tw.destroy()


# ==========================================
# 工具类 2: 自动补全输入框 (Autocomplete)
# ==========================================
class AutocompleteEntry(ttk.Entry):
    """支持 NCBI Taxonomy 实时搜索下拉补全的输入框"""
    _search_cache = {}  # 类级别的缓存，加速相同前缀的搜索，极大降低延迟

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.listbox_win = None
        self.listbox = None
        self.timer = None

        self.bind("<KeyRelease>", self.on_key_release)
        self.bind("<FocusOut>", self.on_focus_out)

    def on_key_release(self, event):
        # 忽略导航键
        if event.keysym in ('Up', 'Down', 'Return', 'Escape', 'Left', 'Right'):
            return

        # 重置防抖定时器，将延迟从 500ms 降低到 250ms
        if self.timer:
            self.after_cancel(self.timer)
        self.timer = self.after(250, self.fetch_suggestions)

    def fetch_suggestions(self):
        text = self.get().strip()
        if len(text) < 2:
            self.close_listbox()
            return

        text_lower = text.lower()
        # 优先读取缓存，实现瞬间响应
        if text_lower in self._search_cache:
            self.show_listbox(self._search_cache[text_lower])
            return

        # 开启后台线程进行 API 请求
        threading.Thread(target=self._ncbi_search, args=(text,), daemon=True).start()

    def _ncbi_search(self, term):
        try:
            handle = Entrez.esearch(db="taxonomy", term=f"{term}*[Scientific Name]", retmax=6)
            record = Entrez.read(handle)
            ids = record["IdList"]

            if not ids:
                self.winfo_toplevel().after(0, self.close_listbox)
                return

            handle = Entrez.esummary(db="taxonomy", id=",".join(ids))
            summaries = Entrez.read(handle)
            names = [s["ScientificName"] for s in summaries]

            # 存入缓存
            self._search_cache[term.lower()] = names

            self.winfo_toplevel().after(0, self.show_listbox, names)
        except Exception as e:
            pass

    def show_listbox(self, names):
        if not names:
            return
        self.close_listbox()

        self.listbox_win = tk.Toplevel(self)
        self.listbox_win.wm_overrideredirect(True)
        self.listbox_win.attributes("-topmost", True)

        x = self.winfo_rootx()
        y = self.winfo_rooty() + self.winfo_height()
        self.listbox_win.wm_geometry(f"+{x}+{y}")

        # 放弃 Listbox，改用 Text 组件以支持富文本 (部分加粗)
        # 背景设置为淡黄色: bg="#ffffe0"
        self.listbox = tk.Text(self.listbox_win, width=self['width'] + 5, height=min(len(names), 6),
                               font=("Arial", 10), bg="#ffffe0", cursor="hand2",
                               wrap="none", highlightthickness=1, highlightbackground="gray",
                               bd=0, spacing1=2, spacing3=2)
        self.listbox.pack(fill="both", expand=True)

        # 定义文字样式标签：加粗突出显示已输入的部分
        self.listbox.tag_configure("bold", font=("Arial", 10, "bold"), foreground="#d35400")  # 橙红色加粗
        self.listbox.tag_configure("hover", background="#1abc9c", foreground="white")

        search_term = self.get().strip().lower()

        for i, name in enumerate(names):
            self.listbox.insert(tk.END, name + "\n")
            # 查找匹配的片段，并赋予 "bold" 样式
            start_idx = name.lower().find(search_term)
            if start_idx != -1:
                end_idx = start_idx + len(search_term)
                self.listbox.tag_add("bold", f"{i + 1}.{start_idx}", f"{i + 1}.{end_idx}")

        self.listbox.configure(state="disabled")  # 禁止用户修改内容

        # 绑定鼠标事件，模拟传统的下拉列表行为
        self.listbox.bind("<Motion>", self._on_listbox_hover)
        self.listbox.bind("<Button-1>", self._on_listbox_click)
        self.listbox.bind("<Leave>", lambda e: self.listbox.tag_remove("hover", "1.0", tk.END))

    def _on_listbox_hover(self, event):
        self.listbox.tag_remove("hover", "1.0", tk.END)
        index = self.listbox.index(f"@{event.x},{event.y}")
        line = index.split(".")[0]
        # 确保鼠标不在空白行
        if self.listbox.get(f"{line}.0", f"{line}.end").strip():
            self.listbox.tag_add("hover", f"{line}.0", f"{line}.end")

    def _on_listbox_click(self, event):
        index = self.listbox.index(f"@{event.x},{event.y}")
        line = index.split(".")[0]
        name = self.listbox.get(f"{line}.0", f"{line}.end")
        if name.strip():
            self.delete(0, tk.END)
            self.insert(0, name)
            self.close_listbox()

    def on_focus_out(self, event):
        self.after(150, self._close_if_no_focus)

    def _close_if_no_focus(self):
        focus_widget = self.focus_get()
        if self.listbox_win and focus_widget != self.listbox and focus_widget != self:
            self.close_listbox()

    def close_listbox(self):
        if self.listbox_win:
            self.listbox_win.destroy()
            self.listbox_win = None
            self.listbox = None


# ==========================================
# 3. 主应用程序类 (Sidebar 侧边栏 & 多生物支持)
# ==========================================
class GeneAnalysisApp:
    def __init__(self, root):
        self.root = root
        self.root.title("Modular Biological Explorer (Gene & Phylogeny)")
        self.root.geometry("1000x750")

        # 存储获取的序列数据 (支持动态多个生物)
        self.seq_data = {}
        self.org_entries = []  # 存储动态生成的 UI 列表
        self.gene_name = ""

        self.create_layout()

    def create_layout(self):
        # 1. 创建左侧 Sidebar
        self.sidebar = tk.Frame(self.root, bg="#2c3e50", width=65)
        self.sidebar.pack(side="left", fill="y")
        self.sidebar.pack_propagate(False)  # 保持固定宽度

        # 2. 创建右侧主内容区
        self.main_container = tk.Frame(self.root)
        self.main_container.pack(side="right", fill="both", expand=True)

        # 3. 初始化并构建各个视图
        self.views = {}
        self.setup_views()
        self.setup_sidebar()

        # 默认展示第一个视图
        self.show_view("fetch")

    def setup_sidebar(self):
        buttons = [
            ("🔍", "Data Fetch (Search Organisms)", "fetch"),
            ("🧬", "Alignment Analysis (Multi-species)", "align"),
            ("🧫", "Gene Segments Visualization", "segments"),
            ("🌳", "Phylogenetic Relationship Tree", "phylo")
        ]

        for icon, text, view_name in buttons:
            btn = tk.Button(self.sidebar, text=icon, font=("Arial", 24), bg="#34495e", fg="white",
                            relief="flat", activebackground="#1abc9c", activeforeground="white",
                            cursor="hand2", command=lambda v=view_name: self.show_view(v))
            btn.pack(fill="x", pady=10, padx=5)
            ToolTip(btn, text)

    def show_view(self, view_name):
        for view in self.views.values():
            view.pack_forget()

        if view_name == "align":
            self.update_align_listbox()

        self.views[view_name].pack(fill="both", expand=True)

    def setup_views(self):
        self.views["fetch"] = ttk.Frame(self.main_container)
        self.views["align"] = ttk.Frame(self.main_container)
        self.views["segments"] = ttk.Frame(self.main_container)
        self.views["phylo"] = ttk.Frame(self.main_container)

        self.build_fetch_view()
        self.build_align_view()
        self.build_segments_view()
        self.build_phylo_view()

    # ------------------------------------------
    # 模块 1: 数据获取 (支持动态多个生物 & 自动补全)
    # ------------------------------------------
    def build_fetch_view(self):
        title = ttk.Label(self.views["fetch"], text="Search & Fetch Gene Sequences from NCBI",
                          font=("Arial", 16, "bold"))
        title.pack(pady=15)

        gene_frame = ttk.LabelFrame(self.views["fetch"], text=" Target Gene (e.g., COX1, TP53, 16S) ", padding=10)
        gene_frame.pack(fill="x", padx=20, pady=5)
        self.gene_entry = ttk.Entry(gene_frame, width=20)
        self.gene_entry.pack(side="left", padx=5)
        self.gene_entry.insert(0, "COX1")

        list_frame = ttk.LabelFrame(self.views["fetch"], text=" Organisms to Compare (Type to auto-search e.g. 'Fe') ",
                                    padding=10)
        list_frame.pack(fill="both", expand=True, padx=20, pady=10)

        tool_frame = ttk.Frame(list_frame)
        tool_frame.pack(fill="x", pady=5)
        ttk.Button(tool_frame, text="➕ Add Organism", command=self.add_organism_row).pack(side="left", padx=5)
        ttk.Button(tool_frame, text="🚀 Fetch All Sequences", command=self.fetch_all_data).pack(side="right", padx=5)

        self.org_list_container = ttk.Frame(list_frame)
        self.org_list_container.pack(fill="both", expand=True, pady=10)

        self.add_organism_row("Homo sapiens")
        self.add_organism_row("Felis catus")
        self.add_organism_row("Canis lupus")

    def add_organism_row(self, default_name=""):
        row = ttk.Frame(self.org_list_container)
        row.pack(fill="x", pady=3)

        # 使用自定义的自动补全输入框代替原有的 ttk.Entry
        entry = AutocompleteEntry(row, width=35)
        entry.pack(side="left", padx=5)
        if default_name:
            entry.insert(0, default_name)

        status = ttk.Label(row, text="Status: Ready", foreground="gray", width=30)
        status.pack(side="left", padx=10)

        remove_btn = ttk.Button(row, text="✖", width=3, command=lambda: self.remove_organism_row(row, entry, status))
        remove_btn.pack(side="left")

        self.org_entries.append({"row": row, "entry": entry, "status": status})

    def remove_organism_row(self, row, entry, status):
        row.destroy()
        self.org_entries = [item for item in self.org_entries if item["entry"] != entry]

    # ------------------------------------------
    # 模块 2: 序列比对 (支持多物种矩阵)
    # ------------------------------------------
    def build_align_view(self):
        # 顶部控制栏
        top_ctrl = ttk.Frame(self.views["align"])
        top_ctrl.pack(fill="x", padx=10, pady=5)

        ttk.Label(top_ctrl, text="Method:").pack(side="left", padx=5)
        self.align_method = ttk.Combobox(top_ctrl, values=["Global", "Local"], state="readonly", width=10)
        self.align_method.current(0)
        self.align_method.pack(side="left", padx=5)

        ttk.Button(top_ctrl, text="▶ Run Alignment", command=self.run_alignment).pack(side="right", padx=10)

        # 拖拽交互区域 Frame
        dnd_frame = ttk.Frame(self.views["align"])
        dnd_frame.pack(fill="x", padx=10, pady=5)

        # 左侧：可用的生物
        src_frame = ttk.LabelFrame(dnd_frame, text="Available Organisms (Drag from here)", padding=5)
        src_frame.pack(side="left", fill="both", expand=True, padx=5)
        self.align_src_list = tk.Listbox(src_frame, height=6, bg="#f0f8ff", selectbackground="#3498db",
                                         activestyle="none", font=("Arial", 10))
        self.align_src_list.pack(fill="both", expand=True)

        # 中间：提示符
        hint_lbl = ttk.Label(dnd_frame, text=" ⇄ \nDrag & Drop", justify="center", foreground="gray")
        hint_lbl.pack(side="left", padx=5)

        # 右侧：目标比对框
        tgt_frame = ttk.LabelFrame(dnd_frame, text="Target Box (Drop here to select)", padding=5)
        tgt_frame.pack(side="left", fill="both", expand=True, padx=5)
        self.align_tgt_list = tk.Listbox(tgt_frame, height=6, bg="#fffae6", selectbackground="#e67e22",
                                         activestyle="none", font=("Arial", 10))
        self.align_tgt_list.pack(fill="both", expand=True)

        # 初始化拖拽状态字典
        self._drag_data = {"item": None, "source": None, "window": None, "index": -1}

        # 绑定鼠标事件以实现原生拖拽体验
        for lb in (self.align_src_list, self.align_tgt_list):
            lb.bind("<ButtonPress-1>", self._on_drag_start)
            lb.bind("<B1-Motion>", self._on_drag_motion)
            lb.bind("<ButtonRelease-1>", self._on_drag_release)

        # 底部：结果输出文本框
        self.align_text = tk.Text(self.views["align"], wrap="none", font=("Courier", 10), bg="#1e1e1e", fg="#d4d4d4")
        self.align_text.pack(fill="both", expand=True, padx=10, pady=10)

        scroll_y = ttk.Scrollbar(self.align_text, orient="vertical", command=self.align_text.yview)
        scroll_x = ttk.Scrollbar(self.align_text, orient="horizontal", command=self.align_text.xview)
        self.align_text.configure(yscrollcommand=scroll_y.set, xscrollcommand=scroll_x.set)
        scroll_y.pack(side="right", fill="y")
        scroll_x.pack(side="bottom", fill="x")

    def _on_drag_start(self, event):
        widget = event.widget
        index = widget.nearest(event.y)
        bbox = widget.bbox(index)
        if not bbox: return
        # 确保点击在项目的有效文本区域内（排除空白处的点击）
        if event.y > bbox[1] + bbox[3]: return

        item = widget.get(index)
        self._drag_data["item"] = item
        self._drag_data["source"] = widget
        self._drag_data["index"] = index

        # 创建无边框悬浮窗，作为跟随鼠标的"影子"
        tw = tk.Toplevel(self.root)
        tw.wm_overrideredirect(True)
        tw.attributes("-topmost", True)
        try:
            tw.attributes("-alpha", 0.8)  # 尝试开启半透明效果
        except tk.TclError:
            pass

        lbl = tk.Label(tw, text=item, bg="#1abc9c", fg="white", padx=10, pady=2, font=("Arial", 10, "bold"),
                       relief="solid", bd=1)
        lbl.pack()
        self._drag_data["window"] = tw
        self._on_drag_motion(event)

    def _on_drag_motion(self, event):
        # 移动鼠标时，影子跟随
        if self._drag_data["window"]:
            x = event.widget.winfo_rootx() + event.x + 10
            y = event.widget.winfo_rooty() + event.y + 10
            self._drag_data["window"].geometry(f"+{x}+{y}")

    def _on_drag_release(self, event):
        if self._drag_data["window"]:
            self._drag_data["window"].destroy()
            self._drag_data["window"] = None

        item = self._drag_data["item"]
        if not item: return

        # 判断鼠标释放时所在的组件
        x, y = event.widget.winfo_rootx() + event.x, event.widget.winfo_rooty() + event.y
        target_widget = event.widget.winfo_containing(x, y)

        source = self._drag_data["source"]
        idx = self._drag_data["index"]

        # 实现列表间的相互移动
        if target_widget == self.align_tgt_list and source == self.align_src_list:
            self.align_src_list.delete(idx)
            self.align_tgt_list.insert(tk.END, item)
        elif target_widget == self.align_src_list and source == self.align_tgt_list:
            self.align_tgt_list.delete(idx)
            self.align_src_list.insert(tk.END, item)

        self._drag_data = {"item": None, "source": None, "window": None, "index": -1}

    def update_align_listbox(self):
        fetched_orgs = list(self.seq_data.keys())
        # 获取已经在目标框内的生物
        tgt_items = list(self.align_tgt_list.get(0, tk.END))

        self.align_src_list.delete(0, tk.END)
        self.align_tgt_list.delete(0, tk.END)

        for org in fetched_orgs:
            if org in tgt_items:
                self.align_tgt_list.insert(tk.END, org)
            else:
                self.align_src_list.insert(tk.END, org)

    # ------------------------------------------
    # 模块 3 & 4: 基因片段与系统发生树
    # ------------------------------------------
    def build_segments_view(self):
        control_frame = ttk.Frame(self.views["segments"])
        control_frame.pack(fill="x", padx=10, pady=5)
        ttk.Button(control_frame, text="Generate Segment Visualization", command=self.draw_gene_segments).pack(
            side="left")
        self.canvas_frame_seg = ttk.Frame(self.views["segments"])
        self.canvas_frame_seg.pack(fill="both", expand=True)

    def build_phylo_view(self):
        control_frame = ttk.Frame(self.views["phylo"])
        control_frame.pack(fill="x", padx=10, pady=5)
        ttk.Button(control_frame, text="Generate Phylogenetic Tree", command=self.draw_phylogenetic_tree).pack(
            side="left")
        self.canvas_frame_phylo = ttk.Frame(self.views["phylo"])
        self.canvas_frame_phylo.pack(fill="both", expand=True)

    # ==========================================
    # 核心逻辑操作
    # ==========================================
    def fetch_all_data(self):
        self.gene_name = self.gene_entry.get()
        self.seq_data.clear()

        for item in self.org_entries:
            org_name = item["entry"].get().strip()
            status_label = item["status"]
            if org_name:
                status_label.config(text="Status: Fetching API...", foreground="blue")
                thread = threading.Thread(target=self.fetch_from_ncbi, args=(org_name, self.gene_name, status_label),
                                          daemon=True)
                thread.start()

    def fetch_from_ncbi(self, org_name, gene_name, status_label):
        try:
            search_term = f"{org_name}[Organism] AND {gene_name}[Gene]"
            handle = Entrez.esearch(db="nucleotide", term=search_term, retmax=1)
            record = Entrez.read(handle)
            handle.close()

            if not record["IdList"]:
                self.root.after(0, lambda: status_label.config(text=f"Status: Not Found!", foreground="red"))
                return

            gene_id = record["IdList"][0]
            fetch_handle = Entrez.efetch(db="nucleotide", id=gene_id, rettype="fasta", retmode="text")
            fasta_data = fetch_handle.read()
            fetch_handle.close()

            seq_record = SeqIO.read(io.StringIO(fasta_data), "fasta")

            self.seq_data[org_name] = seq_record
            self.root.after(0, lambda: status_label.config(text=f"Status: Success ({len(seq_record.seq)} bp)",
                                                           foreground="green"))
        except Exception as e:
            self.root.after(0, lambda: status_label.config(text="Status: API Error", foreground="red"))

    def run_alignment(self):
        # 修改为：从 Target Box 中读取所有需要比对的物种
        selected_orgs = list(self.align_tgt_list.get(0, tk.END))
        if len(selected_orgs) < 2:
            messagebox.showwarning("Selection Error", "Please drag AT LEAST 2 organisms into the Target Box.")
            return

        self.align_text.delete(1.0, tk.END)
        self.align_text.insert(tk.END, f"Aligning {len(selected_orgs)} species ({self.gene_name})...\nPlease wait...\n")
        self.root.update()

        aligner = PairwiseAligner()
        aligner.mode = 'global' if "Global" in self.align_method.get() else 'local'
        aligner.match_score = 2
        aligner.mismatch_score = -1
        aligner.open_gap_score = -2
        aligner.extend_gap_score = -0.5

        # 场景一：只有 2 个物种，输出详细比对图
        if len(selected_orgs) == 2:
            org1, org2 = selected_orgs[0], selected_orgs[1]
            seq1 = self.seq_data[org1].seq[:200]
            seq2 = self.seq_data[org2].seq[:200]

            alignments = aligner.align(seq1, seq2)
            best_alignment = alignments[0]

            result_text = f"Sequence 1: {org1}\nSequence 2: {org2}\n"
            result_text += f"Method: {aligner.mode.capitalize()} Alignment\nScore: {best_alignment.score}\n"
            result_text += "-" * 60 + "\n\n" + str(best_alignment)

            self.align_text.delete(1.0, tk.END)
            self.align_text.insert(tk.END, result_text)

        # 场景二：3 个或更多物种，输出 All-vs-All 得分矩阵
        else:
            result_text = f"=== {aligner.mode.capitalize()} Alignment Matrix (Score) ===\n"
            result_text += "Comparison of First 200 base pairs.\n\n"

            # 表头
            result_text += f"{'Species':<20}"
            for o in selected_orgs:
                result_text += f"{o[:15]:<18}"
            result_text += "\n" + "-" * (20 + 18 * len(selected_orgs)) + "\n"

            # 计算矩阵得分
            for o1 in selected_orgs:
                result_text += f"{o1[:18]:<20}"
                for o2 in selected_orgs:
                    if o1 == o2:
                        result_text += f"{'-':<18}"
                    else:
                        seq1 = self.seq_data[o1].seq[:200]
                        seq2 = self.seq_data[o2].seq[:200]
                        aln = aligner.align(seq1, seq2)[0]
                        result_text += f"{aln.score:<18.1f}"
                result_text += "\n"

            self.align_text.delete(1.0, tk.END)
            self.align_text.insert(tk.END, result_text)

    def draw_gene_segments(self):
        for widget in self.canvas_frame_seg.winfo_children():
            widget.destroy()

        fig, ax = plt.subplots(figsize=(10, 5))

        features_data = [
            (50, 150, "Promoter", "orange", "Initiates transcription"),
            (150, 200, "5' UTR", "lightblue", "Translational regulation"),
            (200, 450, "Exon 1", "lightgreen", "Protein Coding Seq"),
            (450, 600, "Intron", "lightgray", "Spliced out region"),
            (600, 850, "Exon 2", "lightgreen", "Protein Coding Seq"),
            (850, 950, "3' UTR", "lightblue", "mRNA stability")
        ]

        ax.plot([0, 1000], [0.5, 0.5], color='black', linewidth=2, zorder=1)

        for start, end, f_type, color, desc in features_data:
            rect = patches.Rectangle((start, 0.4), end - start, 0.2, linewidth=1, edgecolor='black', facecolor=color,
                                     zorder=2)
            ax.add_patch(rect)
            mid = start + (end - start) / 2
            ax.text(mid, 0.5, f_type, ha='center', va='center', fontsize=9, fontweight='bold', zorder=3)
            ax.annotate(desc, xy=(mid, 0.6), xytext=(mid, 0.8 if start % 200 != 0 else 0.9),
                        ha='center', va='bottom', fontsize=8,
                        bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="gray", alpha=0.9),
                        arrowprops=dict(arrowstyle="->", color="gray"))

        ax.set_xlim(0, 1000)
        ax.set_ylim(0, 1.2)
        ax.set_yticks([])
        ax.set_xlabel("Sequence Position (bp)")
        ax.set_title(f"Abstract Gene Structure Visualization: {self.gene_name}")

        plt.tight_layout()
        canvas = FigureCanvasTkAgg(fig, master=self.canvas_frame_seg)
        canvas.draw()
        canvas.get_tk_widget().pack(fill="both", expand=True)

    def draw_phylogenetic_tree(self):
        for widget in self.canvas_frame_phylo.winfo_children():
            widget.destroy()

        fetched_orgs = list(self.seq_data.keys())
        if len(fetched_orgs) < 2:
            messagebox.showinfo("Need More Data", "Please fetch at least 2 organisms to draw a tree.")
            return

        clean_orgs = [name.replace(" ", "_").replace("(", "").replace(")", "") for name in fetched_orgs]

        if len(clean_orgs) == 2:
            newick = f"({clean_orgs[0]}:0.1, {clean_orgs[1]}:0.1);"
        else:
            newick = clean_orgs[0]
            for i in range(1, len(clean_orgs)):
                newick = f"({newick}:0.15, {clean_orgs[i]}:0.21)"
            newick += ";"

        tree = Phylo.read(io.StringIO(newick), "newick")
        fig, ax = plt.subplots(figsize=(8, 5))

        Phylo.draw(tree, axes=ax, do_show=False)
        ax.set_title(f"Phylogenetic Relationship Tree ({self.gene_name})")

        canvas = FigureCanvasTkAgg(fig, master=self.canvas_frame_phylo)
        canvas.draw()
        canvas.get_tk_widget().pack(fill="both", expand=True)


# ==========================================
# 启动程序
# ==========================================
if __name__ == "__main__":
    root = tk.Tk()
    app = GeneAnalysisApp(root)
    root.mainloop()