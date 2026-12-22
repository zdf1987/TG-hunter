#!/usr/bin/env python3
"""TG-hunter GUI (PySide6). Pages: LPSN, SeqCode, GTDB (ready); NCBI, Integration & download (to come).
The GUI finds the TG-hunter folder (TGH_*.py and lib/) next to itself, or uses the folder chosen once
(menu Settings -> TG-hunter folder), so it can be moved elsewhere.
The work is done by the command-line scripts (TGH_LPSN.py ...), started as separate processes, so that every
run can be repeated from the command line. The program made with PyInstaller runs the scripts itself:
  TG-hunter --cli lpsn fetch ...   ==   python3 TGH_LPSN.py fetch ..."""
import codecs
import json
import os
import re
import shlex
import signal
import subprocess
import sys
import threading

FROZEN = getattr(sys, "frozen", False)
HERE = os.path.dirname(os.path.abspath(sys.executable if FROZEN else __file__))
ROOT = HERE                     # TG-hunter folder (scripts TGH_*.py and lib/); set in main()
if FROZEN:
    sys.path.insert(0, getattr(sys, "_MEIPASS", HERE))


def valid_root(path):
    return bool(path) and os.path.isfile(os.path.join(path, "TGH_LPSN.py")) and \
        os.path.isfile(os.path.join(path, "lib", "lpsn_core.py"))


def _cli():
    """'--cli lpsn ...': run a script inside the program made with PyInstaller."""
    if len(sys.argv) > 2 and sys.argv[1] == "--cli":
        if not FROZEN:
            sys.path.insert(0, HERE)
        # the windowed program (Windows / macOS) may start without sys.stdout: use the pipe the GUI gave it
        for name, fd in (("stdout", 1), ("stderr", 2)):
            if getattr(sys, name) is None:
                try:
                    setattr(sys, name, open(fd, "w", encoding="utf-8", errors="replace", buffering=1,
                                            closefd=False))
                except OSError:
                    setattr(sys, name, open(os.devnull, "w"))
        which = sys.argv[2]
        if which == "lpsn":
            import TGH_LPSN
            sys.exit(TGH_LPSN.main(sys.argv[3:]))
        if which == "gtdb":
            import TGH_GTDB
            sys.exit(TGH_GTDB.main(sys.argv[3:]))
        if which == "seqcode":
            import TGH_SeqCode
            sys.exit(TGH_SeqCode.main(sys.argv[3:]))
        if which == "nearest":
            import TGH_Nearest
            sys.exit(TGH_Nearest.main(sys.argv[3:]))
        if which == "ncbi":
            import TGH_NCBI
            sys.exit(TGH_NCBI.main(sys.argv[3:]))
        if which == "collect":
            import TGH_Collect
            sys.exit(TGH_Collect.main(sys.argv[3:]))
        if which == "tools":
            import TGH_Tools
            sys.exit(TGH_Tools.main(sys.argv[3:]))
        if which == "build16s":
            import TGH_Build16S
            sys.exit(TGH_Build16S.main(sys.argv[3:]))
        sys.exit("unknown module: " + which)


_cli()

from PySide6.QtCore import Qt, QObject, Signal, QTimer, QUrl, QSettings            # noqa: E402
from PySide6.QtGui import (QFont, QFontDatabase, QTextCursor, QDesktopServices, QColor, QBrush, QKeySequence,  # noqa: E402
                           QShortcut, QIcon)
from PySide6.QtWidgets import (QApplication, QMainWindow, QWidget, QTabWidget, QVBoxLayout, QHBoxLayout,  # noqa: E402
                               QGridLayout, QGroupBox, QLabel, QLineEdit, QPushButton, QComboBox, QCheckBox,
                               QRadioButton, QButtonGroup, QDoubleSpinBox, QSpinBox, QPlainTextEdit, QFileDialog,
                               QMessageBox, QDialog, QTreeWidget, QTreeWidgetItem, QAbstractItemView,
                               QSplitter, QListWidget, QListWidgetItem, QHeaderView, QScrollArea,
                               QMenu, QDialogButtonBox, QProgressBar, QToolButton, QSizePolicy)

# the TG-hunter modules (lib/) are imported in main(), once the TG-hunter folder is known
core = sc = gtdb = nearest = ssu16s = collect = None
VERSION = BUILD = ""
ALL_RANKS = ["domain", "kingdom", "phylum", "class", "subclass", "order", "suborder",
             "family", "subfamily", "tribe", "genus", "subgenus", "species", "subspecies", "variety", "genome"]
RANKS = ["domain", "kingdom", "phylum", "class", "order", "family", "genus", "species", "subspecies"]
SEQCODE_RANKS = ["phylum", "class", "order", "family", "genus", "species"]
GTDB_RANKS = ["domain", "phylum", "class", "order", "family", "genus", "species", "genome"]


def load_modules(root):
    global core, sc, gtdb, nearest, ssu16s, collect, VERSION, BUILD, ROOT
    ROOT = root
    if not FROZEN and root not in sys.path:
        sys.path.insert(0, root)
    from lib import lpsn_core, seqcode, gtdb as g, common, nearest as nr, ssu16s as ss, collect as co
    core, sc, gtdb, nearest, ssu16s, collect = lpsn_core, seqcode, g, nr, ss, co
    VERSION, BUILD = common.VERSION, common.BUILD

GUI_VERSION = "1.0"
IS_WIN = sys.platform.startswith("win")

# ====================================================================================== texts
TEXT = {
    "title": ("TG-hunter %s – Taxonomy-based Genome Hunter", "TG-hunter %s – 基于分类的基因组汇集工具"),
    "tab_lpsn": ("2.1 LPSN", "2.1 LPSN"), "tab_seqcode": ("2.2 SeqCode", "2.2 SeqCode"),
    "tab_gtdb": ("2.3 GTDB", "2.3 GTDB"),
    "tab_ncbi": ("NCBI", "NCBI"), "tab_merge": ("3.0 Collect genomes", "3.0 收集基因组"),
    "coming": ("This page will come in a later version.", "此页面将在后续版本中加入。"),
    "task1": ("Task 1 – collect the complete LPSN information", "任务 1：抓取完整的 LPSN 信息"),
    "task2": ("Task 2 – select and export", "任务 2：筛选并导出"),
    "taxon": ("Taxon:", "类群："),
    "taxon_tip": ("Latin name of any rank (species … domain) or LPSN URL; several separated by commas",
                  "任意等级的拉丁名（种……域）或 LPSN 网址；多个用逗号分隔"),
    "top": ("Highest rank:", "最高级："), "bottom": ("Lowest rank:", "最低级："),
    "auto_rank": ("(rank of each taxon)", "（各类群本身的等级）"),
    "choose_rank": ("— please choose —", "— 请选择 —"),
    "rank_detected": ("detected: %s", "识别为：%s"),
    "rank_unknown": ("⚠ Can't tell the rank of %s (genus or class?): choose the highest rank.",
                     "⚠ 无法判断 %s 的等级（属还是纲？），请选择最高级。"),
    "need_top": ("Please choose the highest rank (the rank of %s can't be told from the name).",
                 "请选择最高级（无法从名称判断 %s 的等级）。"),
    "any": ("(any)", "（任意）"),
    "source": ("Source:", "数据来源："), "src_web": ("LPSN web pages (no account)", "LPSN 网页（无需账号）"),
    "src_api": ("LPSN API (free account)", "LPSN API（免费账号）"),
    "email": ("E-mail:", "邮箱："), "password": ("Password:", "密码："),
    "pw_tip": ("The password is not saved.", "密码不会被保存。"),
    "api_only": ("API names only (no names that are not validly published)",
                 "只用 API 的名称（不补充未合格发表的名称）"),
    "csv": ("LPSN CSV file:", "LPSN CSV 文件："),
    "csv_none": ("not used", "不使用"), "csv_auto": ("newest downloaded: %s", "最新下载：%s"),
    "csv_auto_none": ("newest downloaded (none yet)", "最新下载（尚无）"),
    "csv_update": ("Download / update…", "下载 / 更新…"),
    "csv_browse_tip": ("Choose an LPSN CSV file you downloaded yourself", "选择自己下载好的 LPSN CSV 文件"),
    "account": ("LPSN account…", "LPSN 账号…"),
    "account_title": ("LPSN account", "LPSN 账号"),
    "account_text": ("Your free LPSN account (https://lpsn.dsmz.de). It is used for the LPSN API and to download "
                     "the LPSN CSV file.",
                     "你的免费 LPSN 账号（https://lpsn.dsmz.de），用于 LPSN API 和下载 LPSN CSV 文件。"),
    "remember_pw": ("Remember the password on this computer", "在本机记住密码"),
    "remember_tip": ("Saved in the system keyring if available, otherwise (not encrypted) in %s",
                     "有系统密钥环时存在密钥环中，否则（未加密）存在 %s"),
    "account_set": ("account: %s", "账号：%s"), "account_none": ("no account", "未设置账号"),
    "csv_tip": ("Optional (web source): lpsn_gss_*.csv from LPSN, saves requests for species",
                "可选（网页来源）：从 LPSN 下载的 lpsn_gss_*.csv，可减少种的网页请求"),
    "delay": ("Seconds between web requests:", "网页请求间隔（秒）："),
    "refresh": ("Download again (ignore the local cache)", "重新下载（不用本地缓存）"),
    "no_rep": ("Do not download type taxa for representative type species", "不为代表模式种额外下载模式类群"),
    "datadir": ("Data folder:", "数据目录："),
    "browse": ("Browse…", "浏览…"),
    "fetch": ("Fetch", "开始抓取"), "stop": ("Stop", "停止"),
    "results_LPSN": ("Stored LPSN results:", "已保存的 LPSN 结果："),
    "results_SeqCode": ("Stored SeqCode results:", "已保存的 SeqCode 结果："),
    "results_GTDB": ("Stored GTDB results:", "已保存的 GTDB 结果："),
    "from_registry": ("rank from the registry", "等级由注册库确定"),
    "reload": ("Refresh", "刷新"), "open": ("Open / export…", "打开 / 导出…"),
    "delete_result": ("Delete", "删除"),
    "need_taxon": ("Please enter a taxon.", "请输入类群。"),
    "need_account": ("The LPSN API needs your e-mail and password.", "LPSN API 需要邮箱和密码。"),
    "range_bad": ("The highest rank must be above the lowest rank.", "最高级必须高于最低级。"),
    "running": ("A job is running.", "已有任务在运行。"),
    "finished_ok": ("Finished.", "完成。"), "finished_err": ("Finished with errors (exit code %d).", "运行出错（退出码 %d）。"),
    "stopped": ("Stopped by the user.", "已被用户停止。"),
    "no_selection": ("Select a result first.", "请先选择一个结果。"),
    "confirm_delete": ("Delete the stored result\n%s ?", "删除已保存的结果\n%s ？"),
    # result dialog
    "dlg_title": ("LPSN result – %s", "LPSN 结果 – %s"),
    "nom": ("Nomenclatural status", "命名状态"), "tax": ("Taxonomic status", "分类状态"),
    "nom_valid": ("validly published", "合格发表"), "nom_not_valid": ("not validly published", "未合格发表"),
    "nom_pro_valid": ("pro-validly published (Candidatus)", "准合格发表（Candidatus）"),
    "nom_not_pro_valid": ("not pro-validly published", "非准合格发表"),
    "nom_other": ("other (e.g. inaccurate spelling)", "其他（如拼写错误）"),
    "tax_correct": ("correct name", "正确名称"), "tax_synonym": ("synonym", "异名"),
    "tax_preferred": ("preferred name", "首选名称"), "tax_other": ("other (e.g. misspelling)", "其他（如拼写错误）"),
    "ranks": ("Ranks", "等级"), "from": ("from", "从"), "to": ("to", "到"),
    "columns": ("Columns", "显示列"), "dedup": ("Remove duplicate names", "去除重复名称"),
    "dedup_tip": ("Remove synonyms and misspellings whose correct name is also in the table (their child taxa are kept)",
                  "删除正确名称也在表中的异名和拼写错误（它们的子类群保留）"),
    "delete_rows": ("Delete selected rows", "删除选中行"), "restore": ("Restore deleted rows", "恢复已删除行"),
    "expand": ("Expand all", "全部展开"), "collapse": ("Collapse all", "全部折叠"),
    "export": ("Export…", "导出…"), "close": ("Close", "关闭"), "cancel": ("Cancel", "取消"),
    "shown": ("%d of %d taxa shown, %d deleted, %d name groups", "显示 %d / %d 个类群，已删除 %d，名称组 %d 个"),
    "exported": ("%d taxa written to\n%s", "%d 个类群已写入\n%s"),
    "need_openpyxl": ("Excel export needs the Python package openpyxl (pip install openpyxl).",
                      "导出 Excel 需要 Python 包 openpyxl（pip install openpyxl）。"),
    "legend": ("Rows with the same colour: one name group (correct name in bold, with its synonyms / misspellings). "
               "Selecting a taxon selects its child taxa. Double-click: open in LPSN.",
               "同色的行为一个名称组（正确名称加粗，其余为异名或拼写错误）。选中一个类群会同时选中其子类群。双击打开 LPSN 页面。"),
    "sc_task1": ("Task 1 – collect the complete SeqCode Registry information", "任务 1：抓取完整的 SeqCode 注册库信息"),
    "sc_taxon_tip": ("Latin name of any rank or registry link (https://seqco.de/i:<number>); several separated by commas",
                     "任意等级的拉丁名或注册库链接（https://seqco.de/i:<编号>）；多个用逗号分隔"),
    "sc_genomes": ("Type-genome details (size, GC, contigs, N50 …; one more request per species)",
                   "模式基因组详细信息（大小、GC、contig 数、N50 等；每个种多 1 次请求）"),
    "sc_local": ("Local copy of the registry", "注册库本地副本"),
    "sc_local_text": ("Optional: download all names of the chosen statuses once (with type genomes). Later fetches "
                      "then take them from the local copy (fast, also offline). Run again to add new names.",
                      "可选：一次下载所选状态的全部名称（含模式基因组）。之后抓取时直接从本地副本取（快，离线也可用）。再次运行即可补充新名称。"),
    "sc_local_none": ("No local copy yet.", "尚无本地副本。"),
    "sc_local_info": ("Local copy: %d names (%s), %s", "本地副本：%d 个名称（%s），%s"),
    "sc_local_btn": ("Download / update local copy", "下载 / 更新本地副本"),
    "sc_local_refresh": ("Download all again", "全部重新下载"),
    "sc_st_SeqCode": ("SeqCode names (about 3,400; about 1 h the first time)", "SeqCode 名称（约 3,400 个；首次约 1 小时）"),
    "sc_st_ICNP": ("ICNP names (about 36,000; many hours)", "ICNP 名称（约 36,000 个；需数小时）"),
    "sc_st_automated": ("automated discovery (about 10,000; mostly Candidatus, no type genome)",
                        "自动收录（约 10,000 个；多为 Candidatus，无模式基因组）"),
    "sc_need_status": ("Choose at least one status.", "请至少选择一种状态。"),
    "sc_nom_title": ("Status", "状态"), "sc_tax_title": ("Taxonomic status", "分类状态"),
    "sc_nom_seqcode": ("valid (SeqCode)", "合格发表（SeqCode）"), "sc_nom_icnp": ("valid (ICNP)", "合格发表（ICNP）"),
    "sc_nom_icnafp": ("valid (ICNafp)", "合格发表（ICNafp）"),
    "sc_nom_automated": ("automated discovery", "自动收录"), "sc_nom_other": ("other (draft, submitted …)", "其他（草稿、已提交等）"),
    "sc_tax_correct": ("correct name", "正确名称"), "sc_tax_not_correct": ("not the correct name", "非正确名称"),
    "open_page": ("Open the page", "打开页面"),
    "running_cmd": ("Running: ", "运行中："),
    "fuzzy": ("Fuzzy search", "模糊搜索"),
    "fuzzy_tip": ("Every taxon whose name contains the text (case-insensitive). The rank comes from the prefix "
                  "(g__, f__ …), else from the name's ending, else genus. All matches go into one table.",
                  "名称中含有该字符串的所有类群（不区分大小写）。等级取自前缀（g__、f__ 等），否则按名称词尾判断，再否则按属。"
                  "所有匹配结果合并成一张表。"),
    "fuzzy_info": ("fuzzy search: %(rank)s names containing '%(name)s'", "模糊搜索：名称含“%(name)s”的%(rank)s"),
    "fuzzy_count": (" (%d found)", "（找到 %d 个）"),
    "gt_hide_empty": ("Do not show taxa without genomes", "不显示 0 基因组类群"),
    "gt_hide_empty_tip": ("Taxa none of whose genomes is left after the genome filters are not shown",
                          "经基因组筛选后一个基因组都不剩的类群不显示"),
    "all_genomes": ("All genomes", "全部基因组"),
    "gt_task1": ("Task 1 – collect a taxon from the local GTDB index", "任务 1：从本地 GTDB 索引抓取类群"),
    "gt_taxon_tip": ("GTDB name, case-insensitive, rank prefix (g__ …) optional: Bacillus finds Bacillus, Bacillus_A, "
                     "Bacillus_B …; Bacillus_A only that genus; * and ? are wildcards; or a genome accession. Several "
                     "separated by commas",
                     "GTDB 名称，不区分大小写，等级前缀（g__ 等）可加可不加：Bacillus 会找到 Bacillus、Bacillus_A、"
                     "Bacillus_B 等；Bacillus_A 只找这一个属；可用通配符 * 和 ?；也可以输基因组登录号。多个用逗号分隔"),
    "gt_rep": ("Representative of taxa above genus:", "属以上类群的代表："),
    "gt_rep_name": ("type species of the type genus (from the name)", "模式属的模式种（按名称推断）"),
    "gt_rep_quality": ("genome of the highest quality", "质量最高的基因组"),
    "gt_rep_tip": ("Genera always use the GTDB type species of the genus; if none can be found, the genome of the "
                   "highest quality (completeness − 5 × contamination) is used.",
                   "属总是用 GTDB 标记的模式种；找不到时，用质量最高（完整度 − 5 × 污染度）的基因组。"),
    "gt_local": ("Local GTDB index", "本地 GTDB 索引"),
    "gt_local_text": ("All queries use a local copy of the latest GTDB release (about 330 MB to download, indexed on "
                      "this computer). Update when a new release is out (about once a year).",
                      "所有查询都使用最新 GTDB 发布版的本地副本（约下载 330 MB，在本机建索引）。有新版本时更新即可（约一年一次）。"),
    "gt_local_none": ("No local GTDB index yet: download it first.", "尚无本地 GTDB 索引，请先下载。"),
    "gt_local_info": ("Release %s, %d genomes (%s)", "发布版 %s，%d 个基因组（%s）"),
    "gt_mirror": ("Server:", "服务器："), "gt_mirror_au": ("Australia (UQ)", "澳大利亚（UQ）"),
    "gt_mirror_dk": ("Denmark (Aalborg)", "丹麦（奥尔堡）"),
    "gt_local_btn": ("Download / update", "下载 / 更新"), "gt_force": ("Rebuild", "重建"),
    "gt_not_found": ("⚠ %s: not found in the local GTDB index.", "⚠ %s：在本地 GTDB 索引中找不到。"),
    "gt_flag_tip": ("No genome of this taxon meets the quality criteria", "该类群没有一个基因组达到质量要求"),
    "gt_need_prefix": ("⚠ %s: found at several ranks; add the rank prefix (d__, p__, c__, o__, f__, g__, s__), "
                       "e.g. g__Bacillus.",
                       "⚠ %s：在多个等级中都有，请加上表示等级的前缀（d__、p__、c__、o__、f__、g__、s__），如 g__Bacillus。"),
    "gt_matches": ("%s (%d taxa: %s)", "%s（%d 个类群：%s）"),
    "gt_progress_dl": ("Downloading", "下载中"), "gt_progress_ix": ("Indexing", "建索引中"),
    "gt_nom_title": ("Names", "名称"), "gt_nom_latin": ("Latin names", "有拉丁名"),
    "gt_nom_placeholder": ("placeholder names (e.g. UBA1234)", "占位名称（如 UBA1234）"),
    "gt_tax_title": ("Genomes", "基因组"), "gt_tax_type": ("type-strain genomes", "模式菌株基因组"),
    "gt_tax_rep": ("GTDB representatives", "GTDB 代表基因组"), "gt_tax_other": ("other genomes", "其他基因组"),
    "gt_quality": ("Genome quality", "基因组质量"), "gt_min_comp": ("Completeness at least (%)", "完整度不低于（%）"),
    "gt_max_cont": ("Contamination at most (%)", "污染度不高于（%）"),
    "gt_levels": ("Assembly level", "组装水平"), "gt_kinds": ("Genome kind", "基因组类型"),
    "gt_legend": ("Selecting a taxon selects its child taxa and genomes. Double-click: open in GTDB. "
                  "The quality filters apply to the genome rows.",
                  "选中一个类群会同时选中其子类群和基因组。双击打开 GTDB 页面。质量筛选只作用于基因组行。"),
    "sc_legend": ("Selecting a taxon selects its child taxa. Double-click: open in the SeqCode Registry.",
                  "选中一个类群会同时选中其子类群。双击打开 SeqCode 注册库页面。"),
    # ---- help texts ("?" buttons)
    "help_title": ("Help", "说明"),
    "h_taxon_LPSN": ("Taxon: a Latin name of any rank (species … domain), optionally with a rank prefix (g__, f__ …), "
                     "or an LPSN link. Several taxa: separate them with commas; each gives its own result.\n\n"
                     "Fuzzy search: every taxon whose name contains the text (case-insensitive), all in one table. "
                     "The rank searched comes from the prefix, else from the name's ending (-aceae, -ales …), "
                     "else genus.",
                     "类群：任意等级（种……域）的拉丁名，可加等级前缀（g__、f__ 等），也可以是 LPSN 链接。多个类群用逗号分隔，"
                     "每个类群单独生成一个结果。\n\n模糊搜索：名称中含有该字符串的所有类群（不区分大小写），合并成一张表。"
                     "搜索的等级取自前缀，否则按名称词尾（-aceae、-ales 等）判断，再否则按属。"),
    "h_taxon_SeqCode": ("Taxon: a Latin name of any rank (phylum … species), optionally with a rank prefix, or a "
                        "registry link (https://seqco.de/i:<number>). Several taxa: separate them with commas.\n\n"
                        "Fuzzy search: every taxon whose name contains the text, all in one table (rank from the "
                        "prefix, the name's ending, else genus).",
                        "类群：任意等级（门……种）的拉丁名，可加等级前缀，也可以是注册库链接（https://seqco.de/i:<编号>）。"
                        "多个类群用逗号分隔。\n\n模糊搜索：名称中含有该字符串的所有类群，合并成一张表（等级取自前缀、词尾，否则按属）。"),
    "h_taxon_GTDB": ("Taxon: a GTDB name, case-insensitive. Without a suffix all GTDB variants are found "
                     "(Bacillus: Bacillus, Bacillus_A, Bacillus_B …); with a suffix only that taxon (Bacillus_A). "
                     "A rank prefix (g__, f__ …) is needed only if the name exists at several ranks. * and ? are "
                     "wildcards. A genome accession gives its species. Several matches go into one table "
                     "(1, 2, 3 …).\n\nFuzzy search: every taxon whose name contains the text.",
                     "类群：GTDB 名称，不区分大小写。不带后缀时会找到所有 GTDB 变体（Bacillus：Bacillus、Bacillus_A、"
                     "Bacillus_B 等）；带后缀时只找这一个（Bacillus_A）。只有同名出现在多个等级时才需要加等级前缀（g__、f__ 等）。"
                     "可用通配符 * 和 ?。输入基因组登录号会定位到它所在的种。多个匹配合并成一张表（1、2、3……）。\n\n"
                     "模糊搜索：名称中含有该字符串的所有类群。"),
    "h_ranks": ("Highest rank: the table starts at this rank (number 0). If it is above the rank of the taxon, the "
                "taxon's ancestor of that rank is used. It is set from the name automatically; if the rank cannot "
                "be told from the name, the box turns yellow and you choose it.\n\nLowest rank: the table goes down "
                "to this rank. If it is above species, each taxon gets a representative type species with its "
                "type strains (genus: type species; family and above: type genus → type species).",
                "最高级：表格从这一级开始（编号 0）。如果高于输入类群的等级，就取该类群在这一级的上级类群。程序会根据名称自动设定；"
                "无法从名称判断时，框会变黄，需要你选择。\n\n最低级：表格展开到这一级。最低级高于种时，每个类群都会给出代表模式种"
                "及其模式菌株（属：模式种；科及以上：模式属 → 模式种）。"),
    "h_ranks_GTDB": ("Highest rank: the table starts at this rank; set from the local index automatically.\n\n"
                     "Lowest rank: 'All genomes' lists every genome of each species cluster (needed for the genome "
                     "filters in task 2); species or higher gives a shorter table. Taxa above species always get a "
                     "representative species and genome.",
                     "最高级：表格从这一级开始，程序会根据本地索引自动设定。\n\n最低级：选“全部基因组”会列出每个种簇的所有基因组"
                     "（任务 2 的基因组筛选需要它）；选种或更高级，表格更短。种以上的类群总会给出代表种和代表基因组。"),
    "h_source": ("LPSN API (recommended): faster for large taxa; needs your free LPSN account (button 'LPSN "
                 "account…'). The API holds only validly published names; species and subspecies that are not "
                 "validly published are added from the LPSN download file (CSV), downloaded automatically with the "
                 "same account.\n\nLPSN web pages: no account needed; one page per taxon (about 1 per second).",
                 "LPSN API（推荐）：类群大时更快；需要你的免费 LPSN 账号（“LPSN 账号…”按钮）。API 只有合格发表的名称，"
                 "未合格发表的种和亚种从 LPSN 下载文件（CSV）补充，该文件会用同一账号自动下载。\n\nLPSN 网页：不需要"
                 "账号；每个类群读取一个页面（约每秒一个）。"),
    "h_api_only": ("Use only the names of the API (validly published names) and do not add the other names from the "
                   "LPSN download file. Names that were never validly published are then missing.",
                   "只用 API 里的名称（合格发表的名称），不从 LPSN 下载文件补充其他名称。未合格发表的名称会缺失。"),
    "h_csv": ("LPSN CSV file (all validly published genera, species and subspecies). With it, the species are "
              "taken from the file instead of the web pages: far fewer requests for large taxa. 'Download / update' "
              "gets the newest file with your LPSN account; 'Browse…' takes a file you downloaded yourself. Names "
              "validly published in a Validation List then show 'Original publication unavailable'.",
              "LPSN CSV 文件（所有合格发表的属、种、亚种）。使用它时，种的信息从文件中取，不读网页，大类群时请求少得多。"
              "“下载 / 更新…”用你的 LPSN 账号下载最新文件；“浏览…”选择你自己下载好的文件。通过 Validation List 合格发表"
              "的名称，原始文献会显示为“Original publication unavailable”。"),
    "h_account": ("Your free LPSN account (register at https://lpsn.dsmz.de). Used for the LPSN API and to download "
                  "the LPSN CSV file. The password can be remembered on this computer (system keyring if available).",
                  "你的免费 LPSN 账号（在 https://lpsn.dsmz.de 注册），用于 LPSN API 和下载 LPSN CSV 文件。"
                  "密码可以在本机记住（有系统密钥环时存在密钥环中）。"),
    "h_delay": ("Pause between two requests to the server, to be polite to it. Smaller values are faster but may "
                "be refused by the server.",
                "两次请求之间的间隔，避免给服务器造成压力。数值越小越快，但可能被服务器拒绝。"),
    "h_refresh": ("Download everything again instead of using the pages / records kept in the local cache. Use it "
                  "when the data may have changed since the last run.",
                  "全部重新下载，不使用本地缓存的页面或记录。数据可能已更新时使用。"),
    "h_no_rep": ("When the lowest rank is above species, the type genus / type species of a taxon may lie outside "
                 "the collected range and needs extra downloads. Tick this to skip them (no representative species "
                 "for such taxa).",
                 "最低级高于种时，类群的模式属或模式种可能不在抓取范围内，需要额外下载。勾选后跳过这些下载（这类类群就没有代表模式种）。"),
    "h_datadir": ("TG-hunter data folder. 'databases' holds downloaded data (caches, LPSN CSV file, SeqCode local "
                  "copy, GTDB index); 'results' holds the results of task 1. To free space, delete folders in "
                  "'results'; the databases stay.",
                  "TG-hunter 数据目录。其中 databases 存放下载的数据（缓存、LPSN CSV 文件、SeqCode 本地副本、GTDB 索引），"
                  "results 存放任务 1 的结果。清理空间时删除 results 里的文件夹即可，数据库不受影响。"),
    "h_sc_genomes": ("For every species validly published under the SeqCode, read the type-genome record (size, GC, "
                     "contigs, N50, 16S …): one more request per species. Without it only the accession is given.",
                     "为每个 SeqCode 合格发表的种读取模式基因组记录（大小、GC、contig 数、N50、16S 等），每个种多 1 次请求。"
                     "不勾选时只给出登录号。"),
    "h_sc_local": ("Optional local copy of the registry: all names of the ticked statuses are downloaded once (with "
                   "type genomes). Later fetches take them from the local copy (fast, also offline). Run again to "
                   "add new names; 'Download all again' refreshes everything.",
                   "可选的注册库本地副本：一次下载所选状态的全部名称（含模式基因组）。之后抓取时从本地副本取（快，离线也可用）。"
                   "再次运行会补充新名称；“全部重新下载”会刷新全部内容。"),
    "h_gt_rep": ("Representative of taxa above genus. Genera always use the GTDB type species of the genus.\n\n"
                 "Type species of the type genus: the type genus is found from the name (Aerococcaceae → Aerococcus); "
                 "if none is found, the genome of the highest quality is used.\n\nHighest quality: completeness − "
                 "5 × contamination; ties: complete assemblies, larger N50, fewer contigs.",
                 "属以上类群的代表。属总是用 GTDB 标记的模式种。\n\n模式属的模式种：按名称推出模式属（Aerococcaceae → "
                 "Aerococcus）；推不出时用质量最高的基因组。\n\n质量最高：完整度 − 5 × 污染度；同分时依次比较组装完整程度、"
                 "N50 和 contig 数。"),
    "h_gt_local": ("All GTDB queries use a local index of the latest GTDB release (about 330 MB to download, indexed "
                   "on this computer). 'Download / update' checks the release number and downloads only when a new "
                   "release is out (about once a year). Server: choose the faster one. Rebuild: download and index "
                   "again even if up to date.",
                   "所有 GTDB 查询都使用最新发布版的本地索引（约下载 330 MB，在本机建索引）。“下载 / 更新”会检查发布版号，"
                   "只有出了新版本才下载（约一年一次）。服务器：选速度快的。重建：即使已是最新也重新下载并建索引。"),
    "h_results": ("Results of task 1 stored in the data folder. 'Open / export…' opens a window to select rows "
                  "(status, ranks, columns, delete rows) and export them as TSV or Excel. 'Delete' removes "
                  "the stored result (the databases are not touched).",
                  "保存在数据目录中的任务 1 结果。“打开 / 导出…”打开一个窗口，可以筛选行（状态、等级、列、删行），"
                  "导出为 TSV 或 Excel。“删除”删除这个结果（数据库不受影响）。"),
    "h_nom": ("Nomenclatural status in LPSN. Untick a status to hide those names; their child taxa are hidden too.",
              "LPSN 中的命名状态。取消勾选会隐藏这类名称，它们的子类群也一起隐藏。"),
    "h_tax": ("Taxonomic status in LPSN: correct name, synonym, preferred name (names not validly published), other "
              "(e.g. misspellings). Rows of the same colour form a name group: the correct name (bold) with its "
              "synonyms / misspellings.",
              "LPSN 中的分类状态：正确名称、异名、首选名称（未合格发表的名称）、其他（如拼写错误）。同色的行是一个名称组："
              "正确名称（加粗）及其异名或拼写错误。"),
    "h_sc_nom": ("Status in the SeqCode Registry: valid under the SeqCode, ICNP or ICNafp, automated discovery "
                 "(names found automatically, mostly Candidatus, usually without type), other (draft, submitted …).",
                 "SeqCode 注册库中的状态：在 SeqCode、ICNP 或 ICNafp 下合格发表；自动收录（自动发现的名称，多为 Candidatus，"
                 "通常没有模式）；其他（草稿、已提交等）。"),
    "h_sc_tax": ("Whether the registry marks the name as the correct name.", "注册库是否把该名称标为正确名称。"),
    "h_gt_nom": ("Latin names, or placeholder names such as UBA1234 (no Latin name yet).",
                 "有拉丁名的类群，或占位名称（如 UBA1234，尚无拉丁名）。"),
    "h_gt_tax": ("Genome rows to show: type-strain genomes, GTDB species representatives, other genomes. "
                 "Tick all three for all genomes.",
                 "显示哪些基因组行：模式菌株基因组、GTDB 种代表基因组、其他基因组。三项都勾选即为全部基因组。"),
    "h_dlg_ranks": ("Ranks shown in the table. Rows above the highest rank are hidden (their children stay); the "
                    "numbers start again from the highest rank shown.",
                    "表格显示的等级范围。高于最高级的行被隐藏（其子类群保留），编号从显示的最高级重新开始。"),
    "h_gt_quality": ("Filters for the genome rows (CheckM2 completeness and contamination, assembly level, genome "
                     "kind). Taxa none of whose genomes passes stay in the table and are marked red, unless "
                     "'Do not show taxa without genomes' is ticked.",
                     "作用于基因组行的筛选（CheckM2 完整度和污染度、组装水平、基因组类型）。没有一个基因组达标的类群仍保留在表中"
                     "并标红；勾选“不显示 0 基因组类群”时则不显示。"),
    "h_dedup": ("Remove synonyms and misspellings whose correct name is also in the table. Their child taxa are "
                "kept and attached to the next higher row.",
                "删除正确名称也在表中的异名和拼写错误。它们的子类群保留，挂到上一级。"),
    "h_columns": ("Columns of the table and of the exported file. The choice is remembered.",
                  "表格和导出文件中的列。所选的列会被记住。"),
    # ---- TG-hunter folder
    "root_menu": ("Settings", "设置"), "root_item": ("TG-hunter folder…", "TG-hunter 文件夹…"),
    "root_title": ("TG-hunter folder", "TG-hunter 文件夹"),
    "root_ask": ("The TG-hunter folder (with TGH_LPSN.py and the folder lib) was not found next to this program.\n"
                 "Please choose it.",
                 "在本程序所在位置没有找到 TG-hunter 文件夹（含 TGH_LPSN.py 和 lib 文件夹）。\n请选择该文件夹。"),
    "root_bad": ("%s is not a TG-hunter folder (TGH_LPSN.py and lib/ are missing).",
                 "%s 不是 TG-hunter 文件夹（缺少 TGH_LPSN.py 和 lib/）。"),
    "root_now": ("TG-hunter folder in use:\n%s\n\nChoose another one? TG-hunter then restarts with it.",
                 "当前使用的 TG-hunter 文件夹：\n%s\n\n要选择其他文件夹吗？之后需重新启动 TG-hunter。"),
    "root_restart": ("The new folder is used after a restart.", "重新启动后使用新的文件夹。"),
    "language": ("Language", "语言"), "lang_restart": ("The language changes after a restart.", "重新启动后切换语言。"),
    "help": ("Help", "帮助"), "about": ("About", "关于"),
    "about_text": ("TG-hunter %s (GUI %s) – Taxonomy-based Genome Hunter\nCollects related taxa, type strains, 16S rRNA "
                   "genes and genomes from LPSN, SeqCode, GTDB and NCBI.\n\nFree software under the GNU General "
                   "Public License v3.0 (GPL-3.0); no warranty.\nhttps://github.com/zdf1987/TG-hunter\n"
                   "LPSN data: https://lpsn.dsmz.de (CC BY-SA 4.0).",
                   "TG-hunter %s（GUI %s）– 基于分类的基因组汇集工具\n从 LPSN、SeqCode、GTDB 和 NCBI 收集近缘类群、模式菌株、"
                   "16S rRNA 基因和基因组。\n\n自由软件，按 GNU 通用公共许可证第 3 版（GPL-3.0）发布；不提供任何担保。\n"
                   "https://github.com/zdf1987/TG-hunter\nLPSN 数据：https://lpsn.dsmz.de（CC BY-SA 4.0）。"),
    # ---- Identification page
    "tab_ident": ("1.0 Identification", "1.0 鉴定"),
    "id_subtitle": ("Find related type strains and genomes from a genome or a 16S rRNA gene sequence.",
                    "从基因组或 16S rRNA 基因序列寻找近缘模式菌株和基因组。"),
    "id_input": ("Input:", "输入："),
    "id_input_ph": ("FASTA, accessions (GCF_…, NR_…),\n'name, identity' lines or files.\nOne entry per line (see ?).",
                    "FASTA、登录号（GCF_…、NR_…）、\n'名称, 一致性'或文件。\n每行一条（详见 ?）。"),
    "id_choose": ("Choose files…", "选择文件…"), "id_choose_dir": ("Choose folder…", "选择文件夹…"),
    "id_clear": ("Clear", "清空"), "id_open": ("Open…", "打开…"),
    "id_local": ("1. Search against the local database", "1. 检索本地数据库"),
    "id_ncbi": ("2. Search against NCBI recently submitted genomes", "2. 检索 NCBI 新提交的基因组"),
    "id_round2_note": ("Uses the analysis selected under Results (after step 1).", "使用右侧“结果”中选中的分析（第 1 步之后）。"),
    "id_merge_label": ("Merge results of close strains:", "合并近缘菌株的结果："),
    "id_matrix": ("Show overlap matrix", "显示重叠矩阵"),
    "id_auto": ("Auto-search related taxa", "自动检索近缘类群"), "id_auto_btn": ("Auto-search", "自动检索"),
    "id_auto_ncbi": ("NCBI (new genomes)", "NCBI（新基因组）"),
    "id_auto_need": ("Select an analysis under Results (after step 1).", "请先在右侧“结果”中选择一个分析（第 1 步之后）。"),
    "id_auto_confirm": ("Related taxa to search:\n\n%s\n\nStart these searches?",
                        "要检索的近缘类群：\n\n%s\n\n开始这些检索吗？"),
    "id_auto_none": ("No related taxon to search automatically.", "没有可自动检索的近缘类群。"),
    "id_auto_busy": ("%s: a job is already running on this page – not started.", "%s：该页面已有任务在运行，未启动。"),
    "id_auto_started": ("Searches queued on the pages (number): %s", "已在以下页面排队检索（个数）：%s"),
    "id_push_search": ("new search", "新检索"), "id_push_existing": ("existing result", "已有结果"),
    "id_push_reuse": ("same as an earlier input", "与前面的输入相同"),
    "id_push_refresh": ("fetch again: older than 30 days or local database updated",
                        "重新抓取：超过 30 天或本地数据库已更新"),
    "id_push_written": ("Push record: %s", "推送记录：%s"),
    "id_auto_ncbi_note": ("NCBI: %d new genomes of step 2 are listed in the related-taxa file; they will be used by the "
                          "page Collect genomes.",
                          "NCBI：第 2 步的 %d 个新基因组已列在近缘类群文件中，将由“收集基因组”页面使用。"),
    "id_results_title": ("Results", "结果"),
    "id_res_local": ("Against the local database", "本地数据库检索"),
    "id_res_ncbi": ("Against NCBI recently submitted genomes", "NCBI 新提交基因组检索"),
    "id_res_new": ("New genomes", "新基因组"),
    "id_r2_item": ("%s   (%d groups, 16S of %d new genomes%s)", "%s   （%d 组，%d 个新基因组的 16S%s）"),
    "id_r2_staged": (", not yet in the library", "，尚未并入库"),
    "id_addlib_btn": ("Add 16S to library", "将 16S 并入库"),
    "id_save_as": ("Save as…", "另存为…"), "id_export": ("Export…", "导出…"),
    "id_genomes_title": ("Genomes checked – %s", "检查过的基因组 – %s"),
    "id_all_batches": ("all batches", "全部批次"),
    "id_batch_item": ("%s  (%s, %d genomes)", "%s（%s，%d 个基因组）"),
    "id_filter": ("Filter:", "筛选："), "id_only16s": ("with 16S only", "只看有 16S 的"),
    "id_onlykept": ("kept files only", "只看保留了文件的"), "id_shown": ("%d of %d shown", "显示 %d / %d"),
    "id_dedup": ("Remove genomes now in GTDB", "去除已进入 GTDB 的基因组"),
    "id_dedup_done": ("%d checked genomes are now included in the local GTDB release (marked); %d sequences removed "
                      "from the library NCBI_new_genomes.",
                      "%d 个检查过的基因组已包含在本地 GTDB 版本中（已标记）；从 NCBI_new_genomes 库中删除了 %d 条序列。"),
    "id_no_genomes": ("No genome checked yet (round 2 records them here).", "还没有检查过的基因组（第二轮会记录在这里）。"),
    "id_libs": ("16S libraries:", "16S 库："), "id_add_lib": ("Add folder…", "添加文件夹…"),
    "id_desc": ("Description…", "描述…"),
    "id_no_lib": ("No 16S library found yet: build one with 'Build / update…'.",
                  "还没有 16S 库：请用“构建 / 更新…”建库。"),
    "id_build_lib": ("Build / update…", "构建 / 更新…"),
    "id_lib_known": ("The libraries of this folder are already in the list.", "这个文件夹里的库已经在列表中了。"),
    "bl_title": ("Build or update 16S libraries", "构建或更新 16S 库"),
    "bl_intro": ("Tick the libraries to build; they are built one after the other.",
                 "勾选要构建的库，将按顺序逐个构建。"),
    "bl_none": ("Tick at least one library.", "请至少勾选一个库。"),
    "bl_summary": ("16S libraries: %s", "16S 库：%s"),
    "bl_ok": ("done", "完成"), "bl_failed": ("failed", "失败"), "bl_skipped": ("not started", "未开始"),
    "bl_gtdb": ("GTDB: one 16S per GTDB species (recommended)", "GTDB：每个 GTDB 种一条 16S（推荐）"),
    "bl_gtdb_tip": ("Builds the local GTDB index first if there is none (~330 MB download), then downloads the 16S "
                    "file of the same release (~1.5 GB unpacked, deleted afterwards). Run again after a new GTDB "
                    "release.",
                    "如果还没有本地 GTDB 索引，会先建索引（下载约 330 MB），再下载同一版本的 16S 文件（解压后约 1.5 GB，"
                    "建库后删除）。GTDB 发布新版本后再运行一次即可更新。"),
    "bl_ncbi": ("NCBI: 16S of type material (RefSeq)", "NCBI：模式材料的 16S（RefSeq）"),
    "bl_ncbi_tip": ("RefSeq 16S rRNA gene sequences of type material of Bacteria and Archaea (small download).",
                    "细菌和古菌模式材料的 RefSeq 16S rRNA 基因序列（下载量小）。"),
    "bl_custom": ("My own 16S rRNA gene sequences (FASTA)", "自己的 16S rRNA 基因序列（FASTA）"),
    "bl_ltp": ("LTPlus release (FASTA + table)", "LTPlus 版本（FASTA + 表格）"),
    "bl_ltp_link": ("Download the FASTA file and the table of the same release from the LTP website: "
                    "<a href='https://bioinfo.uib.es/ltp/'>bioinfo.uib.es/ltp</a>",
                    "请从 LTP 网站下载同一版本的 FASTA 文件和表格："
                    "<a href='https://bioinfo.uib.es/ltp/'>bioinfo.uib.es/ltp</a>"),
    "bl_files": ("FASTA files:", "FASTA 文件："), "bl_name": ("Library name:", "库名称："),
    "bl_type_all": ("All sequences are type strains", "全部序列均为模式菌株"),
    "bl_fasta": ("LTPlus FASTA:", "LTPlus FASTA："), "bl_csv": ("LTPlus table:", "LTPlus 表格："),
    "bl_mirror": ("GTDB server:", "GTDB 服务器："), "bl_build": ("Build", "构建"),
    "bl_need": ("Choose the input files first.", "请先选择输入文件。"),
    "id_blast": ("BLAST+ folder:", "BLAST+ 文件夹："),
    "id_blast_ph": ("(empty: found in PATH)", "（留空：在 PATH 中查找）"),
    "id_round2_opts": ("Round 2 options", "第二轮选项"),
    "id_strict": ("Strict search (one rank higher)", "严谨搜索（范围放宽一级）"),
    "id_keep": ("Keep downloaded genomes", "保留下载的基因组"),
    "id_threshold": ("Overlap for merging:", "合并重叠度阈值："),
    "id_run": ("Run round 1", "运行第一轮"),
    "id_list": ("Analyses in the data folder:", "数据目录中的分析："),
    "id_results": ("Results…", "查看结果…"), "id_merge": ("Merge…", "合并…"),
    "id_round2": ("Run round 2", "运行第二轮"), "id_folder": ("Open folder", "打开文件夹"),
    "id_item": ("%s   (round %d, %d inputs, %s)", "%s   （第 %d 轮，%d 个输入，%s）"),
    "id_need_input": ("Paste sequences / entries or choose files.", "请粘贴序列或条目，或选择文件。"),
    "id_need_lib": ("Choose at least one 16S library.", "请至少选择一个 16S 库。"),
    "id_merge_ask": ("%d pair(s) of inputs share at least %d %% of their hits.\nReview them and merge?",
                     "有 %d 对输入的命中结果重叠度不低于 %d%%。\n要查看并合并吗？"),
    "id_need_round1": ("Run round 1 first.", "请先运行第一轮。"),
    "id_distant_ask": ("%s: the closest species with a standing name has only %.2f %% identity (< 94.5 %%).\n"
                       "The search is large and its result uncertain. Suggestion: search the 16S in NCBI nr / genome "
                       "databases first, then use TG-hunter to download reference genomes.\n\nSearch anyway by:",
                       "%s：与最近的有正式名称的种的一致性只有 %.2f%%（< 94.5%%）。\n搜索量大且结果不确定。建议先用 16S "
                       "序列在 NCBI 的 nr 库和基因组数据库中检索，获得大致分类地位后再用 TG-hunter 下载参考基因组。\n\n"
                       "仍要搜索的话，按："),
    "id_skip": ("do not search", "不搜索"),
    "id_many_ask": ("%s: %s new genomes in %s %s (> 100).\nLarge analysis with uncertain results. Analyse them anyway?",
                    "%s：%s 个新基因组（> 100），范围：%s %s。\n分析量较大，结果不确定。仍要分析吗？"),
    "id_addlib_ask": ("The 16S genes of %d new NCBI genomes were extracted.\nAdd them to the library "
                      "NCBI_new_genomes (used in later analyses)?",
                      "已提取 %d 个 NCBI 新基因组的 16S 基因。\n要并入 NCBI_new_genomes 库（供以后的分析使用）吗？"),
    "id_addlib_done": ("%d sequences added; the library now has %d sequences.", "已并入 %d 条序列；该库现有 %d 条序列。"),
    "id_res_title": ("Identification results – %s", "鉴定结果 – %s"),
    "id_merge_title": ("Overlap of hits – %s", "命中结果重叠 – %s"),
    "id_pairs": ("Pairs (sorted by overlap); tick the pairs to merge:", "配对（按重叠度排序），勾选要合并的配对："),
    "id_pair_cols": ("Input 1|Input 2|Overlap (%)|Library", "输入 1|输入 2|重叠度 (%)|库"),
    "id_heatmap": ("Overlap matrix (%)", "重叠矩阵 (%)"),
    "id_export_matrix": ("Export matrix…", "导出矩阵…"), "id_export_image": ("Save heat map…", "保存热图…"),
    "id_merge_sel": ("Merge ticked pairs", "合并勾选的配对"),
    "id_merged": ("Groups for round 2:\n%s", "第二轮分组：\n%s"),
    "id_no_overlap": ("Fewer than two inputs with hits: nothing to merge.", "有命中结果的输入少于两个，无需合并。"),
    "id_show": ("Show:", "显示："),
    "id_open_csv": ("Open CSV file", "打开 CSV 文件"),
    "h_id_input": ("One entry per line (several entries and files can be mixed):\n"
                   "- FASTA sequences: 16S genes or a genome (> 500 kb counts as a genome; its 16S genes are located);\n"
                   "- a genome accession alone (GCF_/GCA_…): the genome is downloaded and handled like a genome file;\n"
                   "- a nucleotide accession alone (e.g. NR_025863.1, AB680284): the record is downloaded (16S, or a "
                   "genome if > 500 kb);\n"
                   "- 'name, identity' (separator tab, comma or colon): the closest genome, 16S record or species "
                   "(Latin or GTDB placeholder name) with its 16S identity – no search, conclusion only, not used in "
                   "step 2;\n"
                   "- paths of files ('Choose files…'): genome FASTA, 16S FASTA (.gz allowed) or tables of the lines "
                   "above;\n- paths of folders ('Choose folder…'): all FASTA files in the folder (.fna, .fa, .fasta, "
                   ".fas, .fsa, also .gz; not in subfolders).\nOne input gives result files named after it; several give job_<n>taxa_<date>.",
                   "每行一条（多个条目和文件可以混合）：\n"
                   "- FASTA 序列：16S 基因或基因组（超过 500 kb 视为基因组，会从中定位 16S 基因）；\n"
                   "- 单独一个基因组编号（GCF_/GCA_…）：下载基因组，按基因组文件处理；\n"
                   "- 单独一个核酸登录号（如 NR_025863.1、AB680284）：下载该序列（16S；超过 500 kb 视为基因组）；\n"
                   "- '名称, 一致性'（分隔符为制表符、逗号或冒号）：最相近的基因组、16S 记录或种（拉丁名或 GTDB 占位名）"
                   "及其 16S 一致性——不做检索，只给结论，不参加第 2 步；\n"
                   "- 文件路径（'选择文件…'）：基因组 FASTA、16S FASTA（可为 .gz）或由以上条目组成的表格；\n"
                   "- 文件夹路径（'选择文件夹…'）：文件夹中所有 FASTA 文件（.fna、.fa、.fasta、.fas、.fsa，可为 .gz；"
                   "不含子文件夹）。\n"
                   "一个输入时结果文件以其命名；多个输入时以 job_<条目数>taxa_<日期> 命名。"),
    "h_id_merge": ("Inputs whose hits overlap at least this value are probably close strains: you are offered to "
                   "merge them (step 1: after the search; step 2: before the search) so that step 2 handles them "
                   "together. 'Show overlap matrix' always shows the overlap of hits between the inputs (heat map) – "
                   "useful to see how the inputs relate.",
                   "命中结果重叠度达到该值的输入很可能是近缘菌株：会提示合并（第 1 步在检索之后，第 2 步在检索之前），"
                   "合并后在第 2 步中一起处理。勾选'显示重叠矩阵'则总会显示输入之间命中结果的重叠（热图），便于理解"
                   "各输入之间的关系。"),
    "h_id_auto": ("First select the analysis in the Results box on the right.\nSearches the related taxa of each input on the GTDB, LPSN and SeqCode pages (each page's settings), and lists the new NCBI genomes of step 2.\n\n16S identity to the closest named species → taxon searched\n  ≥ 97 %           genus (its family if the genus has < 20 named species)\n  94.5 – 97 %      family\n  < 94.5 %, or a family with < 10 named species → not searched; search by hand\n\nResults younger than 30 days are reused. What was searched for each input: <prefix>_NN_push_record.tsv.",
                  '请先在右侧“结果”框中选中要分析的任务。\n在 GTDB、LPSN、SeqCode 页面（按各页面当前设置）检索每个输入的近缘类群，并列出第 2 步找到的 NCBI 新基因组。\n\n与最近的有正式名称的种的 16S 一致性 → 检索的类群\n  ≥ 97 %           属（该属有正式名称的种 < 20 个时取科）\n  94.5 – 97 %      科\n  < 94.5 %，或科内有正式名称的种 < 10 个 → 不自动检索，请手动检索\n\n30 天内的已有结果直接复用。每个输入检索了什么：<前缀>_NN_push_record.tsv。'),
    "h_id_res_ncbi": ("Analyses with a step 2: 'Open…' shows the round-2 results; 'Add 16S to library' adds the 16S "
                      "genes of the new genomes found to the library NCBI_new_genomes (if not done yet).",
                      "做过第 2 步的分析：'打开…'显示第二轮结果；'将 16S 并入库'把找到的新基因组的 16S 并入 NCBI_new_genomes "
                      "库（如尚未并入）。"),
    "h_id_new": ("NCBI genomes checked in step 2 that were not in the local GTDB release. Choose a batch and 'Open…' for the list (filter, sort, save, export).\n'Remove genomes now in GTDB': after a GTDB update, marks those now included and removes their 16S from the library NCBI_new_genomes.",
                 '第 2 步检查过、当时不在本地 GTDB 版本中的 NCBI 基因组。选择批次后点“打开…”查看列表（可筛选、排序、另存、导出）。\n“去除已进入 GTDB 的基因组”：GTDB 更新后标记已被收录的基因组，并把它们的 16S 从 NCBI_new_genomes 库中删除。'),
    "h_id_libs": ("16S libraries (folders in data/databases/16S, or added folders). Tick at least one.\n"
                  "'Build / update…' makes them: GTDB (one 16S per GTDB species; builds the GTDB index first if "
                  "needed), NCBI type material, your own FASTA files or an LTPlus release. Recommended: GTDB + NCBI.\n"
                  "'Description…' shows what a library contains.",
                  "16S 库（data/databases/16S 中的文件夹，或添加的文件夹）。至少勾选一个。\n"
                  "“构建 / 更新…”用于建库：GTDB（每个 GTDB 种一条 16S；如需要会先建 GTDB 索引）、NCBI 模式材料、自己的 "
                  "FASTA 文件或 LTPlus 版本。推荐 GTDB + NCBI。\n'描述…'显示库的内容。"),
    "h_id_blast": ("Folder of the BLAST+ programs (blastn, makeblastdb). Empty: they are searched in PATH.",
                   "BLAST+ 程序（blastn、makeblastdb）所在的文件夹。留空则在 PATH 中查找。"),
    "h_id_round2": ("Uses the analysis selected under Results. Searches NCBI genomes of the same taxon that are not in GTDB and compares their 16S with the inputs.\nScope by identity to the closest named species: ≥ 99.8 % species, 98.65–99.8 % genus, 94.5–98.65 % family ('strict': one rank higher); below 94.5 % you are asked.\nGenomes are never downloaded twice; 'Keep downloaded genomes' also keeps the files.\nBLAST+ folder: empty = search PATH.",
                    '使用右侧“结果”中选中的分析。在 NCBI 中搜索同一类群里不在 GTDB 中的基因组，并将其 16S 与输入比较。\n范围按与最近的有正式名称的种的一致性：≥ 99.8 % 种，98.65–99.8 % 属，94.5–98.65 % 科（“严谨搜索”高一级）；低于 94.5 % 时会询问。\n基因组不会重复下载；“保留下载的基因组”同时保留文件。\nBLAST+ 文件夹：留空则在 PATH 中查找。'),
    "h_id_results": ("Analyses of this data folder. 'Open…' shows the result tables (rows with the same species "
                     "in the libraries have the same colour); 'Merge…' shows the overlap of hits between the inputs "
                     "(heat map) and merges inputs for step 2.",
                     "数据目录中的分析。'打开…'显示结果表（各库中种名相同的行同色）；'合并…'显示输入之间命中结果的"
                     "重叠（热图），并为第 2 步合并输入。"),

    # ---- 3.0 collect genomes
    "co_subtitle": ("Integrate the GTDB, LPSN and SeqCode results pushed for identified inputs and the new NCBI genomes "
                    "into one table: one row per genome, species without a genome keep one row.",
                    "把为已鉴定的输入推送得到的 GTDB、LPSN、SeqCode 结果和 NCBI 新基因组整合到一个表中：每个基因组一行，"
                    "没有基因组的种保留一行。"),
    "co_inputs": ("1. Identified inputs", "1. 已鉴定的输入"),
    "co_inputs_ph": ("choose one or more (merged inputs count as one)", "选择一个或多个（合并的输入算一个）"),
    "co_n_selected": ("%d selected", "已选 %d 个"),
    "co_not_pushed": (" (not pushed yet)", "（尚未推送）"),
    "co_rows": ("2. Rows", "2. 行"),
    "co_rank_from": ("Ranks from:", "等级从："), "co_rank_to": ("to:", "到："),
    "co_identity": ("New NCBI genomes: 16S identity to an input ≥", "NCBI 新基因组：与输入的 16S 一致性 ≥"),
    "co_no16s": ("Include genomes without a 16S rRNA gene", "包含缺少 16S rRNA 基因的基因组"),
    "co_columns": ("3. Columns", "3. 列"),
    "co_common": ("Common columns (two or more sources, merged)", "共同列（两个及以上来源，已合并）"),
    "co_cols_default": ("Default", "默认"), "co_cols_all": ("All", "全选"), "co_cols_none": ("None", "全不选"),
    "co_ani_for": ("ANI for genomes with 16S rRNA gene <", "对 16S rRNA 基因 < 以下长度的基因组计算 ANI："),
    "co_ani_go": ("Calculate ANI", "计算 ANI"),
    "co_ani_genome": ("Genome of input %s (given as 16S or name) – cancel to skip", "输入 %s 的基因组（原为 16S 或名称）——取消则跳过"),
    "co_ani_intro": ("%d genomes of the ticked source files have no 16S rRNA gene of at least %d bp; they are compared "
                     "with the genome of each input below (two-way ANI). Inputs given as 16S or name have no genome: "
                     "choose its file, or leave it empty to skip that input. Genomes missing on this computer are "
                     "downloaded.",
                     "勾选的来源文件中有 %d 个基因组没有 ≥ %d bp 的 16S rRNA 基因；将它们与下面每个输入的基因组计算双向 ANI。"
                     "以 16S 或名称输入的没有基因组：请选择其基因组文件，或留空以跳过该输入。本机没有的基因组会自动下载。"),
    "tab_tools": ("Toolbox", "工具箱"),
    "tb_genomes": ("Genome sequence retrieval", "基因组序列获取"), "tb_16s": ("16S rRNA gene sequence retrieval", "16S rRNA 基因序列获取"),
    "tb_ani": ("ANI", "ANI"), "tb_rename": ("Name replacement", "名称替换"),
    "tb_add_files": ("Add files…", "添加文件…"), "tb_add_results": ("Saved results…", "已有结果…"),
    "tb_remove": ("Remove", "移除"), "tb_no_results": ("No results in this data folder yet.", "该数据目录中还没有结果。"),
    "tb_input_ph": ("Either files (Add files… / Saved results…: tables, lists, results of the pages)\n"
                    "or pasted Latin names / genome accessions / 16S accessions, one per line – not both.",
                    "二选一：文件（“添加文件…”/“已有结果…”：表格、列表、各页面结果），\n"
                    "或粘贴的拉丁名 / 基因组登录号 / 16S 登录号，每行一个——不能混用。"),
    "tb_kind_files": ("%d files", "%d 个文件"), "tb_kind_text": ("%d pasted entries", "粘贴了 %d 条"),
    "tb_kind_mixed": ("files and pasted entries mixed", "文件与粘贴内容混在一起"),
    "tb_mixed": ("The box holds files and pasted names together. Use one kind of input at a time: either files or "
                 "pasted names / accessions.",
                 "输入框里同时有文件和粘贴的名称。每次只能用一种输入：文件，或粘贴的名称 / 登录号。"),
    "tb_replace_text": ("The box holds pasted names / accessions. Replace them with the files?",
                        "输入框中是粘贴的名称 / 登录号。用文件替换它们吗？"),
    "tb_names": ("Names:", "命名："), "tb_types": ("Files:", "文件："), "tb_species": ("Species", "种名"), "tb_strain": ("Strain", "菌株号"),
    "tb_accession": ("Accession", "登录号"), "tb_other": ("Other…", "其他…"),
    "tb_template_ask": ("Column headers of the table, joined by '-' (e.g. Species-Strain-Genome accession).\n"
                        "Species, Strain and Accession are always available; other headers must exist in every "
                        "table (else an error).",
                        "表格的列名，用“-”连接（如 Species-Strain-Genome accession）。\n"
                        "Species、Strain、Accession 总是可用；其他列名必须在每个表格中存在（否则报错）。"),
    "tb_lpsn": ("Higher taxa and names without genome: find type genus > type species > type strain in LPSN",
                "高级单元和没有基因组的名称：在 LPSN 中查找模式属 > 模式种 > 模式菌株"),
    "tb_lpsn_short": ("Type strains via LPSN", "通过 LPSN 查找模式菌株"), "tb_all_copies": ("All copies", "所有拷贝"),
    "tb_separate": ("One file per entry", "每条单独一个文件"), "tb_from_genomes": ("Extract from genomes", "从基因组中提取"),
    "tb_out_folder": ("Output folder", "输出文件夹"), "tb_out_fasta": ("Output FASTA", "输出 FASTA"),
    "tb_out_folder_opt": ("Output folder (empty: next to the file)", "输出文件夹（留空：与原文件同目录）"),
    "tb_run_genomes": ("Retrieve genomes", "获取基因组"), "tb_run_16s": ("Retrieve 16S", "获取 16S"),
    "tb_run_ani": ("Calculate ANI", "计算 ANI"), "tb_run_rename": ("Replace", "替换"), "tb_preview": ("Preview", "预览"),
    "tb_add_genomes": ("Add genomes…", "添加基因组…"), "tb_add_folder": ("Add folder…", "添加文件夹…"),
    "tb_acc_ph": ("Genome accessions (GCF_/GCA_…, spaces or commas); downloaded if not on this computer",
                  "基因组登录号（GCF_/GCA_…，空格或逗号分隔）；本机没有的会下载"),
    "tb_matrix": ("Matrix", "矩阵"), "tb_one_many": ("One vs. many", "一对多"),
    "tb_choose_one": ("Choose the 'one' side…", "选择“一”方…"),
    "tb_one_intro": ("Tick the genomes of the 'one' side (one or several). Each is compared with every genome of the "
                     "list; the list is not reduced. All ticked = matrix.",
                     "勾选“一”方的基因组（一个或多个）。每个都与列表中的所有基因组比较，列表不会因此减少。全部勾选 = 矩阵。"),
    "tb_chosen": ("%d chosen", "已选 %d 个"), "tb_all": ("All", "全选"), "tb_none": ("None", "全不选"),
    "filter": ("Filter", "筛选"),
    "tb_xlsx": ("Also Excel (coloured matrix)", "同时输出 Excel（彩色矩阵）"), "tb_prefix": ("File prefix", "文件前缀"),
    "tb_name_table": ("Name table", "名称表"), "tb_from": ("Current names", "现有名称"), "tb_to": ("New names", "新名称"),
    "tb_headers": ("Headers ▾", "列名 ▾"), "tb_clear": ("Clear", "清空"), "tb_format": ("Format", "格式"),
    "tb_fuzzy": ("Fuzzy", "模糊匹配"),
    "tb_need_input": ("Add a table / page result, or paste names or accessions.", "请添加表格 / 页面结果，或粘贴名称或登录号。"),
    "tb_need_out": ("Choose where to write the output.", "请选择输出位置。"),
    "tb_need_genomes": ("Add genome files, a folder or accessions first.", "请先添加基因组文件、文件夹或登录号。"),
    "tb_need_one": ("One vs. many: choose the 'one' side first.", "一对多：请先选择“一”方。"),
    "tb_need_table": ("Choose the name table first.", "请先选择名称表。"),
    "tb_need_files": ("Choose the file to change.", "请选择要替换的文件。"),
    "tb_rename_file": ("File to change", "要替换的文件"),
    "tb_need_from_to": ("Give the current and the new name format (column headers joined by '-').",
                        "请填写现有名称和新名称的格式（用“-”连接的列名）。"),
    "h_tb_genomes": ("Genome files of tables (any page, 3.0 views, own lists; several at once) or pasted names / "
                     "accessions. Local copies are used, the others downloaded.\n"
                     "• Rows with an accession: that genome.\n"
                     "• Genus and higher (LPSN / SeqCode tables, Latin names): type genus > type species > type strain "
                     "> its genome in NCBI. GTDB tables: the representative genome given in the table.\n"
                     "• Species without accession: genome of the type strain.\n"
                     "Names: species / strain / accession, or Other… = column headers 'A-B-C'; genomes given only by "
                     "accession get species name and strain from their NCBI record. "
                     "manifest.tsv and failed.tsv are written to the output folder.",
                     "从表格（各页面结果、3.0 视图、自己的列表，可多选）或粘贴的名称 / 登录号获取基因组文件。本机已有的直接复制，其余下载。\n"
                     "• 有登录号的行：该基因组。\n"
                     "• 属及以上（LPSN / SeqCode 表、拉丁名）：模式属 > 模式种 > 模式菌株 > 其 NCBI 基因组。GTDB 表：表中给出的代表基因组。\n"
                     "• 没有登录号的种：模式菌株的基因组。\n"
                     "命名：种名 / 菌株号 / 登录号，或“其他…”= 列名“A-B-C”；只给登录号的基因组，种名和菌株号取自其 NCBI 记录。"
                     "输出文件夹中另有 manifest.tsv 和 failed.tsv。"),
    "h_tb_16s": ("16S rRNA gene sequences of tables or pasted names / accessions, in this order of sources: 16S accession "
                 "in the table; 16S list of page 3.0; local 16S libraries; LPSN type-strain 16S (higher taxa: type "
                 "genus > type species > type strain); extracted from the genome (downloaded if needed).\n"
                 "Entries given only by accession: species name and strain from the 16S library or the NCBI record "
                 "(genome or nucleotide).\n"
                 "One FASTA (longest copy, or all copies), optional one file per entry, _manifest.tsv, _failed.tsv.",
                 "从表格或粘贴的名称 / 登录号获取 16S rRNA 基因序列，来源依次为：表中的 16S 登录号；3.0 页面的 16S 列表；本地 16S 库；"
                 "LPSN 模式菌株 16S（高级单元：模式属 > 模式种 > 模式菌株）；从基因组中提取（需要时下载）。\n"
                 "只给登录号的条目：种名和菌株号取自 16S 库或 NCBI 记录（基因组或核酸记录）。\n"
                 "输出一个 FASTA（最长拷贝或所有拷贝），可选每条单独一个文件，另有 _manifest.tsv、_failed.tsv。"),
    "h_tb_ani": ("Two-way ANI (enveomics ani.rb method) of genome files, folders (all FASTA files in them) and "
                 "accessions.\nMatrix: all pairs. One vs. many: the chosen genomes against the whole list.\n"
                 "Output: <prefix>_pairs.tsv (all values) and <prefix>_matrix.tsv: upper half ANI, lower half AF "
                 "(matching fragments / fragments of the smaller genome); n.d. = too few matching fragments. "
                 "Pairs calculated before are reused.",
                 "基因组文件、文件夹（其中所有 FASTA）和登录号的双向 ANI（enveomics ani.rb 方法）。\n"
                 "矩阵：所有两两组合。一对多：所选基因组对整个列表。\n"
                 "输出：<前缀>_pairs.tsv（所有数值）和 <前缀>_matrix.tsv：上半区 ANI，下半区 AF（匹配片段 / 较小基因组的片段）；"
                 "n.d. = 匹配片段太少。已算过的组合直接复用。"),
    "h_tb_rename": ("Replaces names in trees, alignments, tables and figures using a name table. Current / new names: "
                    "column headers joined by '-' (e.g. Genome accession → Species-Strain).\n"
                    "Fuzzy: case, space/_ and accession versions ignored; a name matches if it contains the old name "
                    "or the other way round (longest wins). 'Other (plain text)': whole words only.\n"
                    "New files <name>_renamed + _report.tsv; the originals are not changed. Preview only reports.",
                    "根据名称表替换进化树、比对、表格和图中的名称。现有 / 新名称：用“-”连接的列名（如 Genome accession → Species-Strain）。\n"
                    "模糊匹配：忽略大小写、空格与 _、登录号版本号；包含或被包含即匹配（取最长）。“其他（纯文本）”：只替换完整的词。\n"
                    "写出新文件 <名称>_renamed 和 _report.tsv，原文件不变。“预览”只报告不写文件。"),
    "co_dl_tables": ("%d tables", "%d 个表格"),
    "co_ani_input": ("Input", "输入"), "co_ani_file": ("Genome of the input", "输入的基因组"),
    "co_ani_choose": ("Choose…", "选择…"), "co_ani_start": ("Start", "开始"),
    "co_ani_need": ("no genome (input was 16S or a name) – skipped unless you choose a file",
                    "没有基因组（输入为 16S 或名称）——不选择文件则跳过"),
    "co_ani_targets": ("Genomes to compare: ", "待比较的基因组："),
    "co_ani_no_target": ("All genomes of the ticked source files have a 16S rRNA gene of at least %d bp: no ANI is "
                         "needed. Lower the length or tick other files to compare more.",
                         "勾选的来源文件中所有基因组都有 ≥ %d bp 的 16S rRNA 基因，无需计算 ANI。可降低长度或勾选其他文件。"),
    "co_ani_none": ("No genome of the selected inputs: nothing to compare.", "所选输入都没有基因组，无法比较。"),
    "h_co_ani": ("For genomes without a 16S rRNA gene (or a shorter one than set here): two-way ANI between each input genome and these genomes of the ticked source files (method of enveomics ani.rb, BLAST+).\nInputs given only as 16S or name need a genome: you are asked for its file (or skip that input).\nMissing genomes are downloaded. The result appears as source file 'ANI: …' and, after merging, as column 'ANI to <input>'.",
                 '针对缺少 16S rRNA 基因（或 16S 短于设定值）的基因组：计算每个输入基因组与勾选来源文件中这些基因组的双向 ANI（enveomics ani.rb 的方法，BLAST+）。\n只以 16S 或名称输入的需要基因组：会请你选择其文件（也可跳过该输入）。\n本机没有的基因组会自动下载。结果作为来源文件“ANI: …”出现，合并后为“ANI to <输入>”列。'),
    "co_taxcheck": ("NCBI taxonomy check (ANI)", "NCBI 分类核查（ANI）"),
    "co_ani_filter": ("ANI to an input ≥", "与输入的 ANI ≥"),
    "co_ds_item": ("%s   (%d genomes: %d downloaded, %d already local; %s)", "%s   （%d 个基因组：下载 %d，本地已有 %d；%s）"),
    "co_empty_species": ("Species without genome", "没有基因组的种"),
    "co_only_ts_lpsn": ("Type strains (LPSN)", "模式菌株（LPSN）"),
    "co_lpsn_ts": ("LPSN type strains:", "LPSN 模式菌株："),
    "co_lpsn_ts_correct": ("Correct", "正确名称"),
    "co_lpsn_ts_not_valid": ("Not validly published", "未合格发表"),
    "co_lpsn_ts_other": ("Others", "其他"),
    "co_primary": ("Classification followed:", "依据的分类系统："),
    "co_primary_gtdb": ("GTDB", "GTDB"),
    "co_primary_lpsn": ("LPSN", "LPSN"),
    "co_primary_tip": ("Which system decides the species of the table. Species names come first from this system; "
                       "where it has none, the other system fills in.\nGTDB: each genome stands in the species of its "
                       "GTDB cluster.\nLPSN: each LPSN name, synonyms included (in their own genus), gets the genome "
                       "of its type strain - the same genome may stand under a synonym and under the correct name; "
                       "other genomes go to the nearest species by their GTDB cluster.",
                       "决定表中物种的分类系统。物种名称优先取自该系统，没有的再由另一系统补充。\n"
                       "GTDB：每个基因组归入其 GTDB 种。\n"
                       "LPSN：每个 LPSN 名称（包括同义名，位于其原属下）都列出其模式菌株的基因组，同一基因组可同时出现在"
                       "同义名和正确名称下；其他基因组按其 GTDB 种就近归入。"),
    "co_type_lookup": ("Look up missing type-strain genomes in NCBI", "在 NCBI 中查找缺失的模式菌株基因组"),
    "co_type_lookup_tip": ("Type strains (LPSN / SeqCode) that no source file gives a genome for are looked up in NCBI "
                           "(needs network; results kept 30 days). Untick to merge without network.",
                           "来源文件中没有基因组的模式菌株（LPSN / SeqCode）会在 NCBI 中查找（需联网；结果保留 30 天）。"
                           "取消勾选则合并时不联网。"),
    "co_one_strain": ("One genome per strain", "每个菌株一个基因组"),
    "co_one_strain_tip": ("Several genomes of the same strain (e.g. the type strain sequenced by two culture "
                          "collections): only the first is shown – type strain / GTDB representative first. The type "
                          "strain of a synonym counts as another strain.",
                          "同一菌株的多个基因组（如两个保藏中心分别测序的模式菌株）只显示第一个——模式菌株 / GTDB 代表优先。"
                          "异名的模式菌株算作另一个菌株。"),
    "co_only_ts_sc": ("Type strains (SeqCode)", "模式菌株（SeqCode）"),
    "id_auto_for": ("Analysis: %s", "分析：%s"),
    "id_auto_pick": ("← select the analysis under Results on the right", "← 请在右侧“结果”中选中要分析的任务"),
    "co_only_ts": ("Type strains (LPSN / SeqCode)", "模式菌株（LPSN / SeqCode）"),
    "co_only_rep": ("Representatives (GTDB)", "代表菌株（GTDB）"),
    "co_columns_l": ("Columns:", "列："),
    "co_others_of": ("%s: others", "%s：其他"),
    "co_rows_info2": ("%d rows (%d genomes)", "%d 行（%d 个基因组）"),
    "co_files_n": ("2. Source files", "2. 来源文件"),
    "co_merge_n": ("3. Merge", "3. 合并"),
    "h_co_merge": ('Merges the ticked files into one table arranged by classification, with all rows and columns. GTDB, LPSN and SeqCode information is put on a genome only with evidence (accession or strain number). Type strains without a genome in the files are looked up in NCBI (option). Filters and columns are chosen in the table window.',
                   '把勾选的文件合并成一个按分类层级排列的表，保留全部行和列。GTDB、LPSN、SeqCode 的信息只有在有证据（登录号或菌株号）时才放到基因组上。来源文件中没有基因组的模式菌株会在 NCBI 中查找（可选）。筛选和列的选择在表格窗口中进行。'),
    "co_view": ("Filters and columns", "筛选和列"),
    "h_co_view": ("Rows are arranged by classification; No. is renumbered for what is shown. All rows are shown until a filter is ticked.\n• Ranks from … to …: higher taxa stay as headings.\n• New NCBI genomes: 16S identity to an input ≥ value.\n• ANI ≥ value: genomes with an ANI value are judged by ANI only.\n• LPSN type strains (Correct / Not validly published / Others: status of the name in LPSN), Type strains (SeqCode), Representatives (GTDB): only these genomes.\n• Several row filters ticked: a genome kept by any of them is shown (union).\n• One genome per strain: duplicate genomes of the same strain are hidden (the type strain of a synonym counts as another strain).\n• Untick 'genomes without 16S' / 'species without genome' to hide them.\nYellow cells: the sources differ (tool tip). Each source has one 'others' column option. Save as / Export / Download genomes use what is shown.",
                  '行按分类层级排列；编号按当前显示内容重新编排。勾选筛选条件前显示全部行。\n• 等级从……到……：上级单元作为标题保留。\n• NCBI 新基因组：与输入的 16S 一致性 ≥ 设定值。\n• ANI ≥ 设定值：有 ANI 值的基因组只按 ANI 判断。\n• LPSN 模式菌株（正确名称 / 未合格发表 / 其他：该名称在 LPSN 中的状态）、模式菌株（SeqCode）、代表菌株（GTDB）：只显示这些基因组。\n• 勾选多个行筛选条件时，满足其中任一条件的基因组都会显示（并集）。\n• 每个菌株一个基因组：同一菌株的重复基因组只显示一个（异名的模式菌株算作另一个菌株）。\n• 取消勾选“缺少 16S 的基因组”/“没有基因组的种”即隐藏它们。\n黄色单元格：各来源的值不同（悬停查看）。每个来源有一个“其他”列选项。另存为 / 导出 / 下载基因组使用当前显示的内容。'),
    "co_identity_on": ("New NCBI genomes: 16S identity ≥", "NCBI 新基因组：16S 一致性 ≥"),
    "co_others": ("Others", "其他"),
    "co_higher_info": ("Info of higher rank", "上级单元信息"),
    "co_columns_show": ("Columns…", "列…"),
    "co_pub_details": ("Publication details", "发表详情"),
    "co_to_download": ("Download genomes…", "下载基因组…"),
    "co_download": ("Download with NCBI Datasets", "用 NCBI Datasets 下载"),
    "h_co_download": ("Genome list: 'Download genomes…' in a table window, or 'Table…' (any file with GCA_/GCF_ accessions; a header is not needed). Only genomes not yet on this computer are downloaded. Files: data/results/Genomes/<name>/.",
                      '基因组列表：表格窗口中的“下载基因组…”，或“表格…”（任何含 GCA_/GCF_ 登录号的文件，不需要表头）。只下载本机还没有的基因组。文件位置：data/results/Genomes/<名称>/。'),
    "co_dl_none": ("No genome list yet: open a merged table and use 'Download genomes…'.",
                   "尚无基因组列表：打开合并表，使用“下载基因组…”。"),
    "co_dl_list": ("%d genomes from %s", "%d 个基因组，来自 %s"),
    "co_dl_view": ("the rows shown of %s", "%s 中显示的行"),
    "co_dl_view_sel": ("the selected rows of %s", "%s 中选中的行"),
    "co_dl_ready": ("The table as shown (%d genomes) is saved as\n%s\nGo to 'Download with NCBI Datasets' on the "
                    "page and click 'Download'.",
                    "当前显示的表格（%d 个基因组）已保存为\n%s\n请到页面上的“用 NCBI Datasets 下载”点击“下载”。"),
    "co_dl_table": ("Table…", "表格…"),
    "co_dl_name": ("Dataset name:", "数据集名称："),
    "co_type_genome": ("Genome (.fna)", "基因组（.fna）"), "co_type_protein": ("Proteins (.faa)", "蛋白（.faa）"),
    "co_type_gff": ("Annotation (.gff)", "注释（.gff）"), "co_type_cds": ("CDS (.fna)", "CDS（.fna）"),
    "co_type_gbff": ("GenBank (.gbff)", "GenBank（.gbff）"),
    "co_dl_species": ("Species name in file names", "文件名包含种名"),
    "co_dl_go": ("Download", "下载"),
    "co_dl_noacc": ("No genome accession among these rows.", "这些行中没有基因组登录号。"),
    "co_dl_notype": ("Choose at least one file type.", "请至少选择一种文件类型。"),
    "co_dl_exists": ("Dataset %s exists. Add to it / overwrite its files?", "数据集 %s 已存在。是否写入（覆盖同名文件）？"),
    "co_datasets": ("Genome datasets", "基因组数据集"),
    "h_co_datasets": ("Downloaded genome datasets (data/results/Genomes). 'Open…' shows the rows used; failed.txt lists genomes that could not be downloaded, local.tsv where the others are.",
                      '已下载的基因组数据集（data/results/Genomes）。“打开…”显示所用的行；failed.txt 列出未能下载的基因组，local.tsv 记录其余基因组的位置。'),
    "co_files": ("Source files", "来源文件"),
    "co_import": ("Import…", "导入…"), "co_remove": ("Remove", "移除"), "co_show": ("More details", "更多信息"),
    "co_merge": ("Merge", "合并"),
    "co_tables": ("Merged tables", "合并的表"),
    "co_dirty": ("Files or settings changed – merge again.", "文件或设置已更改，需要重新合并。"),
    "co_missing": (" – missing, fetch it on its page", " – 缺失，请在对应页面抓取"),
    "co_imported": ("imported", "导入"),
    "co_need_group": ("Choose at least one identified input.", "请至少选择一个已鉴定的输入。"),
    "co_need_file": ("No source file is ticked.", "没有勾选任何来源文件。"),
    "co_source_q": ("Source of %s?", "%s 的来源？"),
    "co_no_source": ("Choose a result of the selected inputs, or import a file.", "请选择所选输入的结果文件，或导入文件。"),
    "co_conflict": ("Values differ between the sources (the one shown is used):", "各来源的值不同（显示的是采用的值）："),
    "co_filter": ("Filter:", "筛选："), "co_save": ("Save", "保存"),
    "co_rows_info": ("%d rows", "%d 行"),
    "h_co_inputs": ("Inputs (groups) of the identification analyses. Their result files appear under Source files. Inputs never pushed have none: use 'Auto-search related taxa' on page 1.0, or import tables.",
                    '鉴定分析中的输入（组），其结果文件列在“来源文件”中。从未推送过的输入没有文件：请在 1.0 页面使用“自动检索近缘类群”，或导入表格。'),
    "h_co_rows": ("Ranks: which rows are kept (e.g. species to genome). If 'genome' is not in the range, each species "
                  "gets one row with its type-strain / representative genome and the number of genomes.\n"
                  "New NCBI genomes (step 2, not in GTDB) are kept if their 16S identity to one of the inputs reaches "
                  "the threshold.\nGenomes without a 16S rRNA gene (GTDB / SeqCode count 0, or none found in step 2) "
                  "are left out unless ticked.",
                  "等级：保留哪些行（例如从种到基因组）。如果范围不含“基因组”，每个种一行，显示其模式菌株/代表基因组和基因组数。\n"
                  "NCBI 新基因组（第 2 步，不在 GTDB 中）与任一输入的 16S 一致性达到阈值才保留。\n缺少 16S rRNA 基因的基因组"
                  "（GTDB / SeqCode 计数为 0，或第 2 步未找到）默认不包含，勾选后包含。"),
    "h_co_columns": ("Common columns hold information found in two or more sources, merged into one column. Conflicting "
                     "values: nomenclature and taxa LPSN > SeqCode > GTDB, genome information NCBI > GTDB > SeqCode; "
                     "cells with differing values are yellow (tool tip: all values). Columns of one source only are "
                     "listed under that source. The 16S identity to each input is always added.",
                     "共同列是两个及以上来源都有的信息，合并为一列。值冲突时：命名和类群信息 LPSN > SeqCode > GTDB，基因组信息 "
                     "NCBI > GTDB > SeqCode；值不同的单元格标黄（悬停显示所有值）。只有一个来源的列列在该来源下。与每个输入的 "
                     "16S 一致性总会加入。"),
    "h_co_files": ('Result files of the selected inputs and files you imported; untick to leave one out. More details: opens the selected file on the page that made it. To change a result, edit and export it there, then import it here. Any change needs a new merge.',
                   '所选输入的结果文件和你导入的文件；取消勾选即不使用。“更多信息”：在生成该文件的页面打开它。要修改结果，请在那里编辑并导出，再在这里导入。任何更改都需要重新合并。'),
    "h_co_tables": ("Merged tables (data/results/Collect). 'Open…' shows a table with its filters; 'Download genomes…' there passes the rows shown to the download below.",
                    '合并的表（data/results/Collect）。“打开…”显示表格及其筛选；其中的“下载基因组…”把显示的行交给下面的下载。'),
}
COLUMN_TEXT = {
    "nomenclatural_status": "命名状态", "taxonomic_status": "分类状态", "correct_name": "正确名称",
    "proposed_as": "提出方式", "type_species": "代表模式种", "type_strains": "模式菌株", "authors": "作者",
    "year": "年份", "pub_title": "原始文章标题", "pub_link": "文章链接", "ijsem_list_link": "Validation/IJSEM list 链接",
    "lpsn_link": "LPSN 链接", "type_name": "命名模式", "pub_kind": "发表类型", "publication": "出处全文",
    "ijsem_list_kind": "IJSEM list 类型", "ijsem_list": "IJSEM list 全文", "basonym": "基名",
    "risk_group": "风险组", "record_no": "LPSN 编号", "doi_link": "LPSN 永久链接", "group": "名称组", "note": "备注",
}
COLUMN_TEXT_SC = {
    "nomenclatural_status": "状态", "taxonomic_status": "分类状态", "candidatus": "Candidatus",
    "type_species": "代表模式种", "genome_accession": "模式基因组", "genome_database": "基因组数据库",
    "genome_kind": "基因组类型", "assembly_length": "基因组大小（bp）", "gc_content": "GC（%）", "contigs": "contig 数",
    "n50": "N50", "number_of_16s": "16S rRNA 基因数", "most_complete_16s": "最长 16S（bp）", "number_of_23s": "23S rRNA 基因数",
    "number_of_trnas": "tRNA 数", "coding_density": "编码密度（%）", "seq_depth": "测序深度", "sample": "原始数据",
    "type_strains": "模式菌株", "authors": "作者", "year": "年份", "priority_date": "优先日期", "pub_title": "文章标题",
    "pub_link": "文章链接", "publication": "出处", "emended_in": "修订文献", "register": "注册列表",
    "seqcode_link": "SeqCode 链接", "type_name": "命名模式", "record_no": "注册库编号", "note": "备注",
}
# LPSN's terms allow automated download only through the API and the download file, or with the maintainers'
# permission. TG-hunter has not (yet) obtained it for the web pages: warn when they are chosen.
SHOW_LPSN_WEB_NOTICE = True
TEXT.update({
    "web_suppl": ("Also add names from the LPSN web pages (child lists of higher taxa)",
                  "同时从 LPSN 网页补充名称（上级类群的子类群列表）"),
    "h_web_suppl": ("Reads the child lists of higher taxa from the LPSN web pages and adds the names that are in "
                    "neither the API nor the download file (e.g. genera that are not validly published).",
                    "从 LPSN 网页读取上级类群的子类群列表，补充 API 和下载文件中都没有的名称（例如未合格发表的属）。"),
    "lpsn_web_title": ("LPSN web pages", "LPSN 网页"),
    "lpsn_web_notice": ("TG-hunter has not (yet) obtained LPSN's permission for automated access to its web pages: "
                        "LPSN's terms allow automated download only through the API and the download file, or with "
                        "the maintainers' permission (lpsn.dsmz.de/text/copyright).\n\nPlease use the web pages only "
                        "for small, occasional queries for your own research, keep the delay between requests, and "
                        "cite LPSN (CC BY-SA 4.0) when you use the data.",
                        "TG-hunter 目前尚未获得 LPSN 对自动读取网页的许可：按 LPSN 的条款，自动下载数据只能通过 API 和"
                        "下载文件，或须经维护者许可（lpsn.dsmz.de/text/copyright）。\n\n请仅在个人研究中少量、偶尔使用"
                        "网页方式，保持请求间隔，使用数据时请注明引用 LPSN（CC BY-SA 4.0）。"),
    "h_source_notice": ("\n\nNote: TG-hunter has not yet obtained LPSN's permission for automated access to the web "
                        "pages; use them sparingly.",
                        "\n\n注意：TG-hunter 尚未获得 LPSN 对自动读取网页的许可，请谨慎、少量使用网页方式。"),
})
if SHOW_LPSN_WEB_NOTICE:
    for _k in ("h_source", "h_web_suppl"):
        TEXT[_k] = tuple(a + b for a, b in zip(TEXT[_k], TEXT["h_source_notice"]))

RANK_ZH = {"genome": "基因组", "domain": "域", "kingdom": "界", "phylum": "门", "class": "纲", "subclass": "亚纲", "order": "目",
           "suborder": "亚目", "family": "科", "subfamily": "亚科", "tribe": "族", "genus": "属", "subgenus": "亚属",
           "species": "种", "subspecies": "亚种", "variety": "变种"}
LANG = 0


def tr(key, *a):
    t = TEXT[key][LANG]
    return t % a if a else t


def rank_label(r):
    return "%s %s" % (r.capitalize(), RANK_ZH.get(r, "")) if LANG else r.capitalize()


COLUMN_TEXT_GT = {
    "type_species": "代表种", "rep_how": "代表的选取方式", "accession": "基因组登录号", "is_rep": "GTDB 代表基因组",
    "type_material": "模式材料", "type_strains": "模式菌株", "ncbi_name": "NCBI 名称", "strain": "菌株",
    "kind": "基因组类型", "completeness": "完整度（%）", "contamination": "污染度（%）", "genome_size": "基因组大小（bp）",
    "gc": "GC（%）", "contigs": "contig 数", "n50": "N50", "assembly_level": "组装水平",
    "quality": "质量（完整度 − 5 × 污染度）", "ssu_count": "16S rRNA 基因数", "refseq_category": "RefSeq 类别",
    "biosample": "BioSample", "n_genomes": "基因组数", "n_type_genomes": "模式菌株基因组数",
    "type_genomes": "模式菌株基因组列表", "ani_radius": "ANI 半径", "gtdb_synonyms": "GTDB 异名",
    "gtdb_link": "GTDB 链接", "note": "备注",
}


def column_label(key, header, module="LPSN"):
    if not LANG:
        return header
    return {"SeqCode": COLUMN_TEXT_SC, "GTDB": COLUMN_TEXT_GT}.get(module, COLUMN_TEXT).get(key, header)


# ====================================================================================== helpers
def child_env(env=None):
    env = dict(os.environ if env is None else env)
    if getattr(sys, "frozen", False):
        for var in ("LD_LIBRARY_PATH", "DYLD_LIBRARY_PATH"):
            orig = env.pop(var + "_ORIG", None)
            if orig:
                env[var] = orig
            else:
                env.pop(var, None)
    env["PYTHONUNBUFFERED"] = "1"
    env["PYTHONIOENCODING"] = "utf-8"
    env["TGH_NONINTERACTIVE"] = "1"     # scripts never wait for a typed answer; the GUI asks in dialogs
    if not SHOW_LPSN_WEB_NOTICE:
        env["TGH_NO_LPSN_NOTICE"] = "1"
    return env


def open_url(url):
    if getattr(sys, "frozen", False) and sys.platform.startswith("linux"):
        try:
            subprocess.Popen(["xdg-open", url], env=child_env(), stdin=subprocess.DEVNULL,
                             stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, start_new_session=True)
            return
        except OSError:
            pass
    QDesktopServices.openUrl(QUrl(url))


class BuildLibraryDialog(QDialog):
    """Choose the 16S libraries to build (several at once, built one after the other);
    self.jobs = list of TGH_Build16S.py argument lists (after --datadir)."""

    def __init__(self, parent, settings=None):
        super().__init__(parent)
        self.setWindowTitle(tr("bl_title"))
        self.settings = settings
        self.jobs = []
        lay = QVBoxLayout(self)
        lay.addWidget(QLabel(tr("bl_intro")))
        self.kind = {}
        try:
            last = json.loads(settings.value("ident/build_libs", "null") or "null") if settings else None
        except Exception:
            last = None
        for k in ("gtdb", "ncbi", "custom", "ltp"):
            cb = QCheckBox(tr("bl_" + k))
            if k in ("gtdb", "ncbi"):
                cb.setToolTip(tr("bl_%s_tip" % k))
            cb.setChecked(k in (last if isinstance(last, list) else ("gtdb", "ncbi")))
            self.kind[k] = cb
            lay.addWidget(cb)
            if k == "gtdb":
                h = QHBoxLayout()
                h.addSpacing(24)
                h.addWidget(QLabel(tr("bl_mirror")))
                self.mirror = QComboBox()
                self.mirror.addItem("au (University of Queensland)", "au")
                self.mirror.addItem("dk (Aalborg University)", "dk")
                h.addWidget(self.mirror)
                h.addStretch(1)
                lay.addLayout(h)
            elif k == "custom":
                g = QGridLayout()
                g.setColumnMinimumWidth(0, 24)
                self.files = QLineEdit()
                self.files.setPlaceholderText("a.fasta; b.fna.gz")
                bf = QPushButton("…")
                bf.clicked.connect(self.pick_fasta)
                self.name = QLineEdit()
                self.type_all = QCheckBox(tr("bl_type_all"))
                g.addWidget(QLabel(tr("bl_files")), 0, 1)
                g.addWidget(self.files, 0, 2)
                g.addWidget(bf, 0, 3)
                g.addWidget(QLabel(tr("bl_name")), 1, 1)
                g.addWidget(self.name, 1, 2)
                g.addWidget(self.type_all, 2, 2)
                lay.addLayout(g)
            elif k == "ltp":
                g = QGridLayout()
                g.setColumnMinimumWidth(0, 24)
                self.ltp_fa, self.ltp_csv = QLineEdit(), QLineEdit()
                for i, (lab, ed, filt) in enumerate((("bl_fasta", self.ltp_fa, "FASTA (*.fasta *.fa *.fna *.gz);;*"),
                                                     ("bl_csv", self.ltp_csv, "CSV (*.csv *.tsv);;*"))):
                    bb = QPushButton("…")
                    bb.clicked.connect(lambda _=False, e=ed, f=filt: self.pick_one(e, f))
                    g.addWidget(QLabel(tr(lab)), i, 1)
                    g.addWidget(ed, i, 2)
                    g.addWidget(bb, i, 3)
                link = QLabel(tr("bl_ltp_link"))
                link.setOpenExternalLinks(True)
                link.setWordWrap(True)
                g.addWidget(link, 2, 1, 1, 3)
                lay.addLayout(g)
        bb = QHBoxLayout()
        bb.addStretch(1)
        ok = QPushButton(tr("bl_build"))
        ok.setDefault(True)
        ok.clicked.connect(self.accept_args)
        cancel = QPushButton(tr("cancel"))
        cancel.clicked.connect(self.reject)
        bb.addWidget(ok)
        bb.addWidget(cancel)
        lay.addLayout(bb)
        self.resize(600, self.sizeHint().height())

    def pick_fasta(self):
        fs, _ = QFileDialog.getOpenFileNames(self, "", "", "FASTA (*.fasta *.fa *.fna *.fas *.gz);;*")
        if fs:
            self.files.setText("; ".join(fs))
            self.kind["custom"].setChecked(True)
            if not self.name.text():
                self.name.setText(os.path.splitext(os.path.basename(fs[0]))[0].replace(".fasta", "").replace(".fna", ""))

    def pick_one(self, edit, filt):
        f, _ = QFileDialog.getOpenFileName(self, "", "", filt)
        if f:
            edit.setText(f)
            self.kind["ltp"].setChecked(True)

    def accept_args(self):
        jobs = []
        on = [k for k, cb in self.kind.items() if cb.isChecked()]
        if not on:
            QMessageBox.warning(self, "TG-hunter", tr("bl_none"))
            return
        if "gtdb" in on:
            jobs.append(["gtdb", "--mirror", self.mirror.currentData()])
        if "ncbi" in on:
            jobs.append(["ncbi"])
        if "custom" in on:
            fs = [x.strip() for x in self.files.text().split(";") if x.strip()]
            if not fs:
                QMessageBox.warning(self, "TG-hunter", tr("bl_need"))
                return
            job = ["custom"] + [a for f in fs for a in ("-i", f)]
            if self.name.text().strip():
                job += ["--name", self.name.text().strip()]
            if self.type_all.isChecked():
                job.append("--type-all")
            jobs.append(job)
        if "ltp" in on:
            if not (self.ltp_fa.text().strip() and self.ltp_csv.text().strip()):
                QMessageBox.warning(self, "TG-hunter", tr("bl_need"))
                return
            jobs.append(["ltp", "--fasta", self.ltp_fa.text().strip(), "--csv", self.ltp_csv.text().strip()])
        if self.settings is not None:
            self.settings.setValue("ident/build_libs", json.dumps(on))
        self.jobs = jobs
        self.accept()


def script_cmd(module, script):
    if getattr(sys, "frozen", False):
        return [sys.executable, "--cli", module]
    return [sys.executable, os.path.join(ROOT, script)]


def quote(a):
    return shlex.quote(a) if not IS_WIN else ('"%s"' % a if " " in a else a)


def fixed_font():
    return QFontDatabase.systemFont(QFontDatabase.SystemFont.FixedFont)


class Runner(QObject):
    """Runs one command in a background thread; output is buffered and taken by a GUI timer."""
    finished = Signal(int, bool)

    def __init__(self):
        super().__init__()
        self.proc, self.thread, self._stop = None, None, False
        self._buf, self._lock = [], threading.Lock()

    def running(self):
        return self.thread is not None and self.thread.is_alive()

    def take_output(self):
        with self._lock:
            t, self._buf = "".join(self._buf), []
        return t

    def _put(self, t):
        with self._lock:
            self._buf.append(t)

    def start(self, argv, env, shown):
        self._stop = False
        self.thread = threading.Thread(target=self._work, args=(argv, env, shown), daemon=True)
        self.thread.start()

    def _work(self, argv, env, shown):
        self._put("\n$ %s\n" % shown)
        kw = {"creationflags": 0x00000200 | 0x08000000} if IS_WIN else {"start_new_session": True}
        try:
            self.proc = subprocess.Popen(argv, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                         stdin=subprocess.DEVNULL, env=env, cwd=ROOT, **kw)
        except OSError as e:
            self._put("ERROR: %s\n" % e)
            self.finished.emit(255, False)
            return
        dec = codecs.getincrementaldecoder("utf-8")(errors="replace")
        while True:
            chunk = self.proc.stdout.read1(65536)
            if not chunk:
                break
            self._put(dec.decode(chunk))
        rc = self.proc.wait()
        self.proc = None
        self.finished.emit(rc, self._stop)

    def stop(self):
        self._stop = True
        p = self.proc
        if p is None or p.poll() is not None:
            return
        try:
            if IS_WIN:
                subprocess.run(["taskkill", "/F", "/T", "/PID", str(p.pid)], stdout=subprocess.DEVNULL,
                               stderr=subprocess.DEVNULL, creationflags=0x08000000)
            else:
                os.killpg(p.pid, signal.SIGTERM)
        except (OSError, ProcessLookupError):
            pass


class HelpButton(QToolButton):
    """Small '?' button: shows a short explanation of the option next to it."""

    def __init__(self, key, parent=None):
        super().__init__(parent)
        self.key = key
        self.setText("?")
        self.setObjectName("helpButton")
        self.setFixedSize(18, 18)
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.setToolTip(tr(key).split("\n")[0])
        self.clicked.connect(lambda: QMessageBox.information(self, tr("help_title"), tr(self.key)))


def with_help(widget_or_layout, key):
    """Widget (or layout) followed by a help button, as one layout."""
    h = QHBoxLayout()
    h.setContentsMargins(0, 0, 0, 0)
    if isinstance(widget_or_layout, QWidget):
        h.addWidget(widget_or_layout, 1)
    else:
        h.addLayout(widget_or_layout, 1)
    h.addWidget(HelpButton(key))
    return h


def group_help(group_layout, key):
    """Help button on the right of the first line of a group (placed once the group is filled)."""
    def place():
        item = group_layout.itemAt(0)
        w = item.widget() if item else None
        if w is None:
            group_layout.insertWidget(0, HelpButton(key), 0, Qt.AlignmentFlag.AlignRight)
            return
        group_layout.removeWidget(w)
        h = QHBoxLayout()
        h.setContentsMargins(0, 0, 0, 0)
        h.addWidget(w)
        h.addWidget(HelpButton(key))               # next to the line it explains
        h.addStretch(1)
        group_layout.insertLayout(0, h)
    QTimer.singleShot(0, place)


class RowForm:
    """Form laid out row by row: each row is label, widgets and help button side by side, packed to the
    left (text fields grow). Same calls as QGridLayout.addWidget / addLayout (row, column ...)."""
    EXPAND = (QLineEdit, QGroupBox, QListWidget)

    def __init__(self, parent):
        outer = QHBoxLayout(parent)
        self.inner = QWidget()
        # the form takes the whole width: text fields and lists grow with the window, help buttons on the right
        self.inner.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        outer.setContentsMargins(outer.contentsMargins())
        outer.addWidget(self.inner, 1)
        self.v = QVBoxLayout(self.inner)
        self.v.setContentsMargins(0, 0, 0, 0)
        self.v.setSpacing(6)
        self.rows = {}
        self.order = []
        self.expanding = set()

    def _row(self, row):
        if row not in self.rows:
            h = QHBoxLayout()
            h.setSpacing(6)
            self.rows[row] = h
            self.order.append(row)
            self.v.addLayout(h)
        return self.rows[row]

    def addWidget(self, w, row, col=0, rowspan=1, colspan=1, *a):
        grow = isinstance(w, self.EXPAND) or isinstance(w, PathEdit) or getattr(w, "_grow", False)
        if isinstance(w, QLabel) and w.wordWrap():
            grow = True
            w.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        if isinstance(w, (QLineEdit, PathEdit)):
            w.setMinimumWidth(120)
            w.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Fixed)
        self._row(row).addWidget(w, 1 if grow else 0)
        if grow:
            self.expanding.add(row)

    def indent(self, row):
        """Start the row with a small indentation (sub-options)."""
        self._row(row).addSpacing(24)

    def addLayout(self, lay, row, col=0, rowspan=1, colspan=1, *a):
        self._row(row).addLayout(lay, 1 if self._grows(lay) else 0)
        if self._grows(lay):
            self.expanding.add(row)

    @staticmethod
    def _grows(lay):
        """A layout that starts with a stretch (buttons on the right) takes the whole row."""
        item = lay.itemAt(0) if lay.count() else None
        return bool(item and item.spacerItem())

    def header(self, row, title, help_key):
        """Bold title of a following group, with its help button."""
        lab = QLabel(title)
        lab.setStyleSheet("font-weight: 600;")
        h = self._row(row)
        h.addWidget(lab)
        h.addWidget(HelpButton(help_key))

    def setRowStretch(self, row, n):
        self.v.addStretch(n)

    def done(self):
        for r in self.order:
            if r in self.expanding:
                continue
            h = self.rows[r]
            h.addStretch(1)                      # help button right next to the row's content


def fit_to_screen(w, width, height):
    """Initial size: the wanted size, but at most 90 % of the screen (small laptop screens)."""
    scr = QApplication.primaryScreen()
    if scr is not None:
        g = scr.availableGeometry()
        width, height = min(width, int(g.width() * 0.9)), min(height, int(g.height() * 0.9))
    w.resize(width, height)


def group_header(layout, group, help_key):
    """Put the group's title, with a help button, on a line of its own above the group."""
    lab = QLabel(group.title())
    lab.setStyleSheet("font-weight: 600;")
    group.setTitle("")
    h = QHBoxLayout()
    h.setContentsMargins(0, 4, 0, 0)
    h.addWidget(lab)
    h.addWidget(HelpButton(help_key))
    h.addStretch(1)
    layout.addLayout(h)


class LogView(QPlainTextEdit):
    def __init__(self):
        super().__init__()
        self.setReadOnly(True)
        self.setFont(fixed_font())
        self.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.setMaximumBlockCount(50000)

    def feed(self, text):
        if not text:
            return
        c = self.textCursor()
        c.movePosition(QTextCursor.MoveOperation.End)
        c.insertText(text.replace("\r\n", "\n").replace("\r", "\n"))
        self.verticalScrollBar().setValue(self.verticalScrollBar().maximum())


class PathEdit(QWidget):
    def __init__(self, kind="dir", file_filter=""):
        super().__init__()
        self.kind, self.filter = kind, file_filter
        lay = QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.edit = QLineEdit()
        b = QPushButton(tr("browse"))
        b.clicked.connect(self.browse)
        lay.addWidget(self.edit, 1)
        lay.addWidget(b)

    def browse(self):
        if self.kind == "dir":
            p = QFileDialog.getExistingDirectory(self, "", self.text() or ROOT)
        elif self.kind == "save":
            p, _ = QFileDialog.getSaveFileName(self, "", self.text() or ROOT, self.filter)
        else:
            p, _ = QFileDialog.getOpenFileName(self, "", os.path.dirname(self.text()) or ROOT, self.filter)
        if p:
            self.edit.setText(p)

    def text(self):
        return self.edit.text().strip()

    def setText(self, t):
        self.edit.setText(t or "")


def rank_combo(with_auto=None, ranks=None):
    c = QComboBox()
    if with_auto:
        c.addItem(with_auto, "")
    for r in ranks or RANKS:
        c.addItem(tr("all_genomes") if r == "genome" else rank_label(r), r)
    return c


def set_combo(c, data):
    i = c.findData(data)
    if i >= 0:
        c.setCurrentIndex(i)


# ====================================================================================== LPSN page
class BaseTab(QWidget):
    """What the module pages share: rank detection, running the script, the list of stored results."""
    module, cli, script = "LPSN", "lpsn", "TGH_LPSN.py"
    ranks = RANKS

    def init_base(self, settings):
        self.settings = settings
        self.runner = Runner()
        self.runner.finished.connect(self.on_finished)
        self.timer = QTimer(self)
        self.timer.setInterval(150)
        self.timer.timeout.connect(self.poll)
        self.dialogs = []
        self.unknown_names = []

    def poll(self):
        t = self.runner.take_output()
        if t:
            self.log.feed(t)
            self.on_output(t)

    def on_output(self, text):
        pass

    def describe(self, name, rank):
        return rank_label(rank) if rank != "link" else tr("from_registry")

    def add_fuzzy(self, f, row):
        self.fuzzy = QCheckBox(tr("fuzzy"))
        self.fuzzy.setToolTip(tr("fuzzy_tip"))
        self.fuzzy.setChecked(self.settings.value(self.module.lower() + "/fuzzy", "false") == "true")
        self.fuzzy.toggled.connect(lambda on: (self.settings.setValue(self.module.lower() + "/fuzzy",
                                                                      "true" if on else "false"), self.guess_top()))
        f.addWidget(self.fuzzy, row, 3)
        f.addWidget(HelpButton("h_taxon_" + self.module), row, 4)

    def fuzzy_rank(self, name):
        """Rank searched by the fuzzy search: prefix, else the name's ending, else genus."""
        from lib.common import guess_rank
        prank, bare = core.split_prefix(name)
        g = prank or guess_rank(bare)
        return g if g in RANKS else "genus"

    def fuzzy_count(self, name, rank):
        return None

    def is_link(self, text):
        return False

    def busy_buttons(self):
        return [self.btn_fetch]

    def after_run(self):
        pass

    def datadir_path(self):
        return self.datadir.text() or os.path.join(ROOT, "data")

    def form(self, group):
        f = RowForm(group)
        self._forms = getattr(self, "_forms", []) + [f]
        return f

    def rank_widgets(self, f, row):
        """Highest / lowest rank and the line telling the detected rank; returns the next row."""
        self.top = rank_combo(tr("auto_rank"), [r for r in self.ranks if r != "genome"])
        self.top.insertItem(0, tr("choose_rank"), "?")
        self.top.setCurrentIndex(1)
        self.top.activated.connect(lambda *_: self.mark_top(False))
        self.bottom = rank_combo(None, self.ranks)
        set_combo(self.bottom, "species")
        f.addWidget(QLabel(tr("top")), row, 0)
        f.addWidget(self.top, row, 1)
        f.addWidget(QLabel(tr("bottom")), row, 2)
        f.addWidget(self.bottom, row, 3)
        f.addWidget(HelpButton("h_ranks_GTDB" if self.module == "GTDB" else "h_ranks"), row, 4)
        row += 1
        self.rank_info = QLabel("")
        self.rank_info.setWordWrap(True)
        f.addWidget(self.rank_info, row, 1, 1, 3)
        self.taxon.textChanged.connect(self.guess_top)
        return row + 1

    def check_ranks(self):
        """(top, bottom) or None after telling the user what is wrong."""
        if self.runner.running():
            QMessageBox.information(self, "TG-hunter", tr("running"))
            return None
        if not self.taxon.text().strip():
            QMessageBox.warning(self, "TG-hunter", tr("need_taxon"))
            return None
        top, bottom = self.top.currentData(), self.bottom.currentData()
        if top == "?":
            QMessageBox.warning(self, "TG-hunter", tr("need_top", ", ".join(self.unknown_names)))
            return None
        if top and not (ALL_RANKS.index(top) <= ALL_RANKS.index(bottom)):
            QMessageBox.warning(self, "TG-hunter", tr("range_bad"))
            return None
        return top, bottom

    def results_group(self):
        g2 = QGroupBox(tr("task2"))
        v2 = QVBoxLayout(g2)
        group_help(v2, "h_results")
        v2.addWidget(QLabel(tr("results_" + self.module)))
        self.results = QListWidget()
        self.results.itemDoubleClicked.connect(lambda *_: self.open_result())
        v2.addWidget(self.results, 1)
        b2 = QHBoxLayout()
        br = QPushButton(tr("reload"))
        br.clicked.connect(self.reload_results)
        bd = QPushButton(tr("delete_result"))
        bd.clicked.connect(self.delete_result)
        bo = QPushButton(tr("open"))
        bo.clicked.connect(self.open_result)
        b2.addWidget(br)
        b2.addWidget(bd)
        b2.addStretch(1)
        b2.addWidget(bo)
        v2.addLayout(b2)
        return g2

    def finish_layout(self, g1, g2):
        """Task 1 | task 2 side by side above the log; all three can be resized (with minimum sizes)."""
        for f in getattr(self, "_forms", []):
            f.done()
        scroll = QScrollArea()
        scroll.setWidget(g1)
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        scroll.setMinimumWidth(380)
        # the right part scrolls too instead of squeezing its buttons and lists
        right = QScrollArea()
        right.setWidget(g2)
        right.setWidgetResizable(True)
        right.setFrameShape(QScrollArea.Shape.NoFrame)
        right.setMinimumWidth(240)
        hs = QSplitter(Qt.Orientation.Horizontal)
        hs.addWidget(scroll)
        hs.addWidget(right)
        hs.setStretchFactor(0, 3)
        hs.setStretchFactor(1, 2)
        hs.setChildrenCollapsible(False)
        hs.setMinimumHeight(200)
        self.log = LogView()
        self.log.setMinimumHeight(80)
        vs = QSplitter(Qt.Orientation.Vertical)
        vs.addWidget(hs)
        vs.addWidget(self.log)
        vs.setStretchFactor(0, 3)
        vs.setStretchFactor(1, 1)
        vs.setChildrenCollapsible(False)
        lay = QVBoxLayout(self)
        lay.addWidget(vs)
        self._g1, self._g2, self._scroll, self._hs, self._vs = g1, g2, scroll, hs, vs

    # ---- panel sizes: fitted to the content by default, the user's own sizes are kept between sessions
    LOG_HEIGHT, TASK2_WIDTH = 170, 480

    def natural_size(self):
        """Width of task 1 that shows its settings without empty space, and the height they need."""
        h = self._g1.sizeHint()
        bar = self._scroll.verticalScrollBar().sizeHint().width()
        return h.width() + bar + 4, h.height() + 4

    def fit_panels(self):
        w, h = self.natural_size()
        tw = sum(self._hs.sizes()) or self._hs.width()
        left = max(380, min(w, tw - 240))
        self._hs.setSizes([left, tw - left])
        th = sum(self._vs.sizes()) or self._vs.height()
        top = max(200, min(h, th - 80))
        self._vs.setSizes([top, th - top])

    def restore_panels(self):
        hs = self.settings.value(self.cli + "/hsplit")
        vs = self.settings.value(self.cli + "/vsplit")
        if hs is not None and vs is not None and self._hs.restoreState(hs) and self._vs.restoreState(vs):
            return
        # pages not shown yet have no final size: fit them the first time they appear
        self._need_fit = True
        if self.isVisible():
            self.showEvent(None)

    def showEvent(self, e):
        if e is not None:
            super().showEvent(e)
        if getattr(self, "_need_fit", False):
            self._need_fit = False
            QTimer.singleShot(0, self.fit_panels)

    def save_panels(self):
        self.settings.setValue(self.cli + "/hsplit", self._hs.saveState())
        self.settings.setValue(self.cli + "/vsplit", self._vs.saveState())

    # ---- rank of the input
    def mark_top(self, on):
        self.top.setStyleSheet("QComboBox { background: #fff3b0; border: 2px solid #d9534f; }" if on else "")
        if not on and self.top.currentData() != "?":
            self.rank_info.setStyleSheet("")
            if self.unknown_names:
                self.rank_info.setText("")

    def unknown_msg(self, names):
        return tr("rank_unknown", ", ".join(names))

    def detect_rank(self, name):
        from lib.common import guess_rank
        if self.is_link(name):
            return "link"
        prank, bare = core.split_prefix(name)
        return prank or guess_rank(bare)

    def guess_top(self):
        names = [x.strip() for x in self.taxon.text().split(",") if x.strip()]
        if names and getattr(self, "fuzzy", None) is not None and self.fuzzy.isChecked():
            self.unknown_names = []
            parts = []
            for n in names:
                r = self.fuzzy_rank(n)
                c = self.fuzzy_count(n, r)
                parts.append(TEXT["fuzzy_info"][LANG] % {"rank": rank_label(r), "name": core.split_prefix(n)[1]} +
                             ("" if c is None else tr("fuzzy_count", c)))
            ranks = {self.fuzzy_rank(n) for n in names}
            set_combo(self.top, ranks.pop() if len(ranks) == 1 else "")
            self.mark_top(False)
            self.rank_info.setStyleSheet("color: gray;")
            self.rank_info.setText("; ".join(parts))
            return
        ranks = [self.detect_rank(n) for n in names]
        self.unknown_names = [n for n, r in zip(names, ranks) if r not in self.ranks and r != "link"]
        known = {r for r in ranks if r in self.ranks}
        if "link" in ranks:
            known.add("link")
        if not names:
            self.rank_info.setText("")
            set_combo(self.top, "")
            self.mark_top(False)
        elif self.unknown_names:
            set_combo(self.top, "?")
            self.mark_top(True)
            self.rank_info.setStyleSheet("color: #c9302c; font-weight: bold;")
            self.rank_info.setText(self.unknown_msg(self.unknown_names))
        else:
            set_combo(self.top, known.pop() if len(known) == 1 else "")
            self.mark_top(False)
            self.rank_info.setStyleSheet("color: gray;")
            self.rank_info.setText(tr("rank_detected", ", ".join(
                "%s = %s" % (n, self.describe(n, r)) for n, r in zip(names, ranks))))

    # ---- running the script
    def command_text(self, args):
        if "fetch" in args and self.fuzzy.isChecked():
            args = args + ["--fuzzy"]
        return "python3 %s " % self.script + " ".join(quote(a) for a in args)

    def preview(self):
        """Command line of the current settings (or of the running job) for the status bar."""
        if self.runner.running():
            return tr("running_cmd") + getattr(self, "_shown", "")
        try:
            return self.command_text(self.fetch_args())
        except Exception:
            return ""

    def enqueue(self, jobs):
        """Searches pushed by another page: [(taxon text, result label)], run one after the other."""
        self.queue = getattr(self, "queue", []) + list(jobs)
        if not self.runner.running():
            self.run_next()

    def run_next(self):
        while getattr(self, "queue", None):
            taxon, label = self.queue.pop(0)
            if getattr(self, "fuzzy", None) is not None:
                self.fuzzy.setChecked(False)
            self.taxon.setText(taxon)
            self.guess_top()
            if self.top.currentData() == "?":
                set_combo(self.top, "")
            self._label = label
            self.fetch()
            self._label = None
            if self.runner.running():
                return True
        return False

    def start(self, args, env):
        if getattr(self, "_label", None) and "fetch" in args:
            args = args + ["--label", self._label]
        if "fetch" in args and self.fuzzy.isChecked():
            args = args + ["--fuzzy"]
        argv = script_cmd(self.cli, self.script) + args
        shown = "python3 %s " % self.script + " ".join(quote(a) for a in args)
        self._shown = shown
        for b in self.busy_buttons():
            b.setEnabled(False)
        self.btn_stop.setEnabled(True)
        self.timer.start()
        self.runner.start(argv, env, shown)

    def on_finished(self, rc, stopped):
        self.timer.stop()
        self.log.feed(self.runner.take_output())
        self.log.feed("\n%s\n" % (tr("stopped") if stopped else tr("finished_ok") if rc == 0 else tr("finished_err", rc)))
        for b in self.busy_buttons():
            b.setEnabled(True)
        self.btn_stop.setEnabled(False)
        self.reload_results()
        self.after_run()
        if getattr(self, "queue", None) and not stopped:
            QTimer.singleShot(200, self.run_next)
        elif stopped:
            self.queue = []

    # ---- task 2
    def reload_results(self):
        self.results.clear()
        for d in core.list_results(self.datadir_path(), self.module):
            try:
                meta = self._meta(d)
            except Exception:
                continue
            it = QListWidgetItem("%s   (%s → %s, %d taxa, %s, %s)" % (
                meta.get("top"), rank_label(meta.get("top_rank", "")), rank_label(meta.get("bottom_rank", "")),
                meta.get("taxa", 0), meta.get("source", ""), meta.get("date", "")))
            it.setData(Qt.ItemDataRole.UserRole, d)
            self.results.addItem(it)

    @staticmethod
    def _meta(d):
        with open(os.path.join(d, "lpsn_records.json"), encoding="utf-8") as f:
            head = f.read(4000)
        m = re.search(r'"meta":\s*(\{.*?\})', head, re.S)
        if m:
            try:
                return json.loads(m.group(1))
            except ValueError:
                pass
        return core.load_result(d)[0]

    def current_result(self):
        it = self.results.currentItem()
        if not it:
            QMessageBox.information(self, "TG-hunter", tr("no_selection"))
            return None
        return it.data(Qt.ItemDataRole.UserRole)

    def open_result(self):
        d = self.current_result()
        if d:
            dlg = ResultDialog(d, self.settings, self, module=self.module)
            self.dialogs.append(dlg)
            dlg.show()

    def delete_result(self):
        d = self.current_result()
        if d and QMessageBox.question(self, "TG-hunter", tr("confirm_delete", d)) == QMessageBox.StandardButton.Yes:
            import shutil
            shutil.rmtree(d, ignore_errors=True)
            self.reload_results()



class LpsnTab(BaseTab):
    module, cli, script = "LPSN", "lpsn", "TGH_LPSN.py"

    def __init__(self, settings):
        super().__init__()
        self.init_base(settings)

        # ---- task 1
        g1 = QGroupBox(tr("task1"))
        f = self.form(g1)
        row = 0
        self.taxon = QLineEdit()
        self.taxon.setPlaceholderText("Aerococcaceae, https://lpsn.dsmz.de/genus/abiotrophia")
        self.taxon.setToolTip(tr("taxon_tip"))
        f.addWidget(QLabel(tr("taxon")), row, 0)
        f.addWidget(self.taxon, row, 1, 1, 2)
        self.add_fuzzy(f, row)
        row = self.rank_widgets(f, row + 1)
        self.src_web = QRadioButton(tr("src_web"))
        self.src_api = QRadioButton(tr("src_api"))
        grp = QButtonGroup(self)
        grp.addButton(self.src_api)
        grp.addButton(self.src_web)
        self.src_api.setChecked(True)
        f.addWidget(QLabel(tr("source")), row, 0)
        f.addWidget(self.src_api, row, 1)
        f.addWidget(self.src_web, row, 2, 1, 2)
        f.addWidget(HelpButton("h_source"), row, 4)
        row += 1
        self.account_btn = QPushButton(tr("account"))
        self.account_btn.clicked.connect(self.ask_account)
        self.account_label = QLabel()
        self.api_only = QCheckBox(tr("api_only"))
        self.api_box = QWidget()
        al = QHBoxLayout(self.api_box)
        al.setContentsMargins(20, 0, 0, 0)
        al.addWidget(self.api_only)
        al.addWidget(HelpButton("h_api_only"))
        al.addStretch(1)
        f.addWidget(self.api_box, row, 0, 1, 5)
        self.api_help = self.api_box
        row += 1
        self.web_suppl = QCheckBox(tr("web_suppl"))
        self.suppl_box = QWidget()
        sl = QHBoxLayout(self.suppl_box)
        sl.setContentsMargins(20, 0, 0, 0)
        sl.addWidget(self.web_suppl)
        sl.addWidget(HelpButton("h_web_suppl"))
        sl.addStretch(1)
        f.addWidget(self.suppl_box, row, 0, 1, 5)
        self.web_suppl.toggled.connect(lambda on: on and self.web_notice())
        self.api_only.toggled.connect(lambda on: self.web_suppl.setEnabled(not on) or self.source_changed())
        row += 1
        self.csv_combo = QComboBox()
        self.csv_combo.setToolTip(tr("csv_tip"))
        self.csv_combo.activated.connect(self.csv_chosen)
        self.csv_btn = QPushButton(tr("csv_update"))
        self.csv_btn.clicked.connect(self.update_csv)
        self.csv_browse = QPushButton(tr("browse"))
        self.csv_browse.setToolTip(tr("csv_browse_tip"))
        self.csv_browse.clicked.connect(self.browse_csv)
        self.csv_label = QLabel(tr("csv"))
        self.csv_combo.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToContents)
        f.addWidget(self.csv_label, row, 0)
        f.addWidget(self.csv_browse, row, 1)
        f.addWidget(self.csv_btn, row, 2)
        f.addWidget(HelpButton("h_csv"), row, 4)
        row += 1
        f.indent(row)
        f.addWidget(self.csv_combo, row, 1)
        row += 1
        al2 = QHBoxLayout()
        al2.addWidget(self.account_btn)
        al2.addWidget(self.account_label)
        f.indent(row)
        f.addLayout(al2, row, 1, 1, 3)
        f.addWidget(HelpButton("h_account"), row, 4)
        row += 1
        self.delay = QDoubleSpinBox()
        self.delay.setRange(0.2, 30)
        self.delay.setSingleStep(0.5)
        self.delay.setValue(1.0)
        f.addWidget(QLabel(tr("delay")), row, 0)
        f.addWidget(self.delay, row, 1)
        f.addWidget(HelpButton("h_delay"), row, 4)
        row += 1
        self.refresh = QCheckBox(tr("refresh"))
        self.no_rep = QCheckBox(tr("no_rep"))
        f.addWidget(self.refresh, row, 0, 1, 4)
        f.addWidget(HelpButton("h_refresh"), row, 4)
        row += 1
        f.addWidget(self.no_rep, row, 0, 1, 4)
        f.addWidget(HelpButton("h_no_rep"), row, 4)
        row += 1
        self.datadir = PathEdit("dir")
        f.addWidget(QLabel(tr("datadir")), row, 0)
        f.addWidget(self.datadir, row, 1, 1, 3)
        f.addWidget(HelpButton("h_datadir"), row, 4)
        row += 1
        bl = QHBoxLayout()
        self.btn_fetch = QPushButton(tr("fetch"))
        self.btn_stop = QPushButton(tr("stop"))
        self.btn_stop.setEnabled(False)
        self.btn_fetch.clicked.connect(self.fetch)
        self.btn_stop.clicked.connect(self.runner.stop)
        bl.addStretch(1)
        bl.addWidget(self.btn_fetch)
        bl.addWidget(self.btn_stop)
        f.addLayout(bl, row, 0, 1, 4)
        f.setRowStretch(row + 1, 1)
        self.src_web.toggled.connect(self.source_changed)
        self._loading = True

        self.finish_layout(g1, self.results_group())
        self.load_settings()
        self.source_changed()
        self.reload_results()
        self.fill_csv_combo()
        self._loading = False
        self.src_web.toggled.connect(lambda on: on and self.web_notice())
        self.datadir.edit.editingFinished.connect(self.reload_results)
        self.datadir.edit.editingFinished.connect(self.fill_csv_combo)

    def web_notice(self):
        """Reminder when the LPSN web pages are chosen (automated access needs LPSN's permission)."""
        if SHOW_LPSN_WEB_NOTICE and not getattr(self, "_loading", False):
            QMessageBox.information(self, tr("lpsn_web_title"), tr("lpsn_web_notice"))

    # ---- settings
    def load_settings(self):
        s = self.settings
        self.datadir.setText(s.value("lpsn/datadir", os.path.join(ROOT, "data")))
        from lib.common import saved_password
        self.user = s.value("lpsn/email", "")
        self.pw = saved_password(self.user)
        self.csv_mode = s.value("lpsn/csv", "auto")
        self.update_account_label()
        self.delay.setValue(float(s.value("lpsn/delay", 1.0)))
        set_combo(self.bottom, s.value("lpsn/bottom", "species"))
        if s.value("lpsn/source", "api") == "web":
            self.src_web.setChecked(True)
        self.web_suppl.setChecked(s.value("lpsn/web_suppl", "false") == "true")

    def save_settings(self):
        s = self.settings
        s.setValue("lpsn/datadir", self.datadir.text())
        s.setValue("lpsn/email", self.user)
        s.setValue("lpsn/csv", self.csv_mode)
        s.setValue("lpsn/delay", self.delay.value())
        s.setValue("lpsn/bottom", self.bottom.currentData())
        s.setValue("lpsn/source", "api" if self.src_api.isChecked() else "web")
        s.setValue("lpsn/web_suppl", "true" if self.web_suppl.isChecked() else "false")

    def source_changed(self):
        api = self.src_api.isChecked()
        self.api_box.setVisible(api)
        self.suppl_box.setVisible(api)
        csv = not (api and self.api_only.isChecked())    # the download file serves both sources
        self.csv_combo.setEnabled(csv)
        self.csv_browse.setEnabled(csv)
        self.csv_label.setEnabled(csv)

    # ---- account and CSV file
    def update_account_label(self):
        self.account_label.setText(tr("account_set", self.user) if self.user else tr("account_none"))

    def ask_account(self):
        from lib.common import save_password
        remember = self.settings.value("lpsn/remember_pw", "true") == "true"
        dlg = AccountDialog(self.user, self.pw, remember, self)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            old = self.user
            self.user, self.pw, remember = dlg.values()
            self.settings.setValue("lpsn/remember_pw", "true" if remember else "false")
            if old and old != self.user:
                save_password(old, "")
            if self.user:
                save_password(self.user, self.pw if remember else "")
            self.update_account_label()
            self.save_settings()
            return True
        return False

    def need_account(self):
        return bool(self.user and self.pw) or self.ask_account() and bool(self.user and self.pw)

    def busy_buttons(self):
        return [self.btn_fetch, self.csv_btn]

    def after_run(self):
        self.fill_csv_combo()

    def fill_csv_combo(self):
        from lib import lpsn_download
        c = self.csv_combo
        c.clear()
        c.addItem(tr("csv_none"), "")
        newest = lpsn_download.newest_local(os.path.join(self.datadir_path(), "databases", "LPSN", "download"))
        c.addItem(tr("csv_auto", os.path.basename(newest)) if newest else tr("csv_auto_none"), "auto")
        if self.csv_mode not in ("", "auto"):
            c.addItem(self.csv_mode, self.csv_mode)
        set_combo(c, self.csv_mode)

    def csv_chosen(self):
        self.csv_mode = self.csv_combo.currentData()
        self.fill_csv_combo()

    def browse_csv(self):
        start = self.csv_mode if self.csv_mode not in ("", "auto") else os.path.expanduser("~")
        p, _ = QFileDialog.getOpenFileName(self, tr("csv"), start, "CSV (*.csv);;All files (*)")
        if p:
            self.csv_mode = p
            self.fill_csv_combo()
            self.save_settings()

    def update_csv(self):
        if self.runner.running():
            QMessageBox.information(self, "TG-hunter", tr("running"))
            return
        if not self.need_account():
            return
        self.csv_mode = "auto"
        args = ["--datadir", self.datadir_path(), "csv", "--user", self.user]
        env = child_env()
        env["LPSN_PASSWORD"] = self.pw
        self.start(args, env)

    # ---- task 1
    def fetch_args(self):
        top, bottom = self.top.currentData(), self.bottom.currentData()
        args = ["--datadir", self.datadir_path(), "fetch", "-t", self.taxon.text().strip(), "--bottom", bottom]
        if top and top != "?":
            args += ["--top", top]
        if self.src_api.isChecked():
            args += ["--source", "api", "--user", self.user or "<e-mail>"]
            if self.api_only.isChecked():
                args.append("--api-only")
            else:
                if self.csv_mode:
                    args += ["--csv", self.csv_mode]
                if self.web_suppl.isChecked():
                    args.append("--web-supplement")
        else:
            args += ["--source", "web"]
            if self.csv_mode:
                args += ["--csv", self.csv_mode]
        if abs(self.delay.value() - 1.0) > 1e-9:
            args += ["--delay", "%g" % self.delay.value()]
        if self.refresh.isChecked():
            args.append("--refresh")
        if self.no_rep.isChecked():
            args.append("--no-rep")
        return args

    def fetch(self):
        if not self.check_ranks():
            return
        env = child_env()
        if self.src_api.isChecked():
            if not self.need_account():
                return
            env["LPSN_PASSWORD"] = self.pw
        self.save_settings()
        self.start(self.fetch_args(), env)



class SeqCodeTab(BaseTab):
    module, cli, script = "SeqCode", "seqcode", "TGH_SeqCode.py"
    ranks = SEQCODE_RANKS
    STATUSES = ["SeqCode", "ICNP", "automated"]

    def __init__(self, settings):
        super().__init__()
        self.init_base(settings)
        g1 = QGroupBox(tr("sc_task1"))
        f = self.form(g1)
        row = 0
        self.taxon = QLineEdit()
        self.taxon.setPlaceholderText("Tangaroaeota, https://seqco.de/i:49689")
        self.taxon.setToolTip(tr("sc_taxon_tip"))
        f.addWidget(QLabel(tr("taxon")), row, 0)
        f.addWidget(self.taxon, row, 1, 1, 2)
        self.add_fuzzy(f, row)
        row = self.rank_widgets(f, row + 1)
        self.genomes = QCheckBox(tr("sc_genomes"))
        self.genomes.setChecked(True)
        f.addWidget(self.genomes, row, 0, 1, 4)
        f.addWidget(HelpButton("h_sc_genomes"), row, 4)
        row += 1
        self.delay = QDoubleSpinBox()
        self.delay.setRange(0.1, 30)
        self.delay.setSingleStep(0.1)
        self.delay.setValue(0.5)
        f.addWidget(QLabel(tr("delay")), row, 0)
        f.addWidget(self.delay, row, 1)
        f.addWidget(HelpButton("h_delay"), row, 4)
        row += 1
        self.refresh = QCheckBox(tr("refresh"))
        f.addWidget(self.refresh, row, 0, 1, 4)
        f.addWidget(HelpButton("h_refresh"), row, 4)
        row += 1
        self.datadir = PathEdit("dir")
        f.addWidget(QLabel(tr("datadir")), row, 0)
        f.addWidget(self.datadir, row, 1, 1, 3)
        f.addWidget(HelpButton("h_datadir"), row, 4)
        row += 1
        # local copy
        f.header(row, tr("sc_local"), "h_sc_local")
        row += 1
        gl = QGroupBox()
        ll = QVBoxLayout(gl)
        t = QLabel(tr("sc_local_text"))
        t.setWordWrap(True)
        t.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        ll.addWidget(t)
        self.st = {}
        for st in self.STATUSES:
            cb = QCheckBox(tr("sc_st_" + st))
            cb.setChecked(st == "SeqCode")
            ll.addWidget(cb)
            self.st[st] = cb
        hl = QHBoxLayout()
        self.local_info = QLabel()
        self.local_refresh = QCheckBox(tr("sc_local_refresh"))
        self.btn_local = QPushButton(tr("sc_local_btn"))
        self.btn_local.clicked.connect(self.update_local)
        hl.addWidget(self.local_info, 1)
        hl.addWidget(self.local_refresh)
        hl.addWidget(self.btn_local)
        ll.addLayout(hl)
        f.addWidget(gl, row, 0, 1, 4)
        row += 1
        bl = QHBoxLayout()
        self.btn_fetch = QPushButton(tr("fetch"))
        self.btn_stop = QPushButton(tr("stop"))
        self.btn_stop.setEnabled(False)
        self.btn_fetch.clicked.connect(self.fetch)
        self.btn_stop.clicked.connect(self.runner.stop)
        bl.addStretch(1)
        bl.addWidget(self.btn_fetch)
        bl.addWidget(self.btn_stop)
        f.addLayout(bl, row, 0, 1, 4)
        f.setRowStretch(row + 1, 1)
        self.finish_layout(g1, self.results_group())
        s = self.settings
        self.datadir.setText(s.value("seqcode/datadir", s.value("lpsn/datadir", os.path.join(ROOT, "data"))))
        self.delay.setValue(float(s.value("seqcode/delay", 0.5)))
        set_combo(self.bottom, s.value("seqcode/bottom", "species"))
        self.genomes.setChecked(s.value("seqcode/genomes", "true") == "true")
        self.reload_results()
        self.after_run()
        self.datadir.edit.editingFinished.connect(self.reload_results)
        self.datadir.edit.editingFinished.connect(self.after_run)

    def save_settings(self):
        s = self.settings
        s.setValue("seqcode/datadir", self.datadir.text())
        s.setValue("seqcode/delay", self.delay.value())
        s.setValue("seqcode/bottom", self.bottom.currentData())
        s.setValue("seqcode/genomes", "true" if self.genomes.isChecked() else "false")

    def is_link(self, text):
        return bool(re.search(r"seqco\.de/(i:|names/)\d+|^\d+$", text.strip()))

    def busy_buttons(self):
        return [self.btn_fetch, self.btn_local]

    def after_run(self):
        info = sc.mirror_info(self.datadir_path())
        self.local_info.setText(tr("sc_local_info", info["names"], ", ".join(info["statuses"]), info["date"])
                                if info else tr("sc_local_none"))

    def common_args(self):
        args = []
        if abs(self.delay.value() - 0.5) > 1e-9:
            args += ["--delay", "%g" % self.delay.value()]
        return args

    def fetch_args(self):
        top, bottom = self.top.currentData(), self.bottom.currentData()
        args = ["--datadir", self.datadir_path(), "fetch", "-t", self.taxon.text().strip(), "--bottom", bottom]
        if top and top != "?":
            args += ["--top", top]
        if not self.genomes.isChecked():
            args.append("--no-genomes")
        if self.refresh.isChecked():
            args.append("--refresh")
        return args + self.common_args()

    def fetch(self):
        if not self.check_ranks():
            return
        self.save_settings()
        self.start(self.fetch_args(), child_env())

    def update_local(self):
        if self.runner.running():
            QMessageBox.information(self, "TG-hunter", tr("running"))
            return
        sts = [k for k, c in self.st.items() if c.isChecked()]
        if not sts:
            QMessageBox.warning(self, "TG-hunter", tr("sc_need_status"))
            return
        args = ["--datadir", self.datadir_path(), "local", "--status", ",".join(sts)]
        if self.local_refresh.isChecked():
            args.append("--refresh")
        self.save_settings()
        self.start(args + self.common_args(), child_env())


class GtdbTab(BaseTab):
    module, cli, script = "GTDB", "gtdb", "TGH_GTDB.py"
    ranks = GTDB_RANKS

    def __init__(self, settings):
        super().__init__()
        self.init_base(settings)
        self._backend = None
        g1 = QGroupBox(tr("gt_task1"))
        f = self.form(g1)
        row = 0
        self.taxon = QLineEdit()
        self.taxon.setPlaceholderText("Aerococcaceae, Bacillus, GCF_000160075.2")
        self.taxon.setToolTip(tr("gt_taxon_tip"))
        f.addWidget(QLabel(tr("taxon")), row, 0)
        f.addWidget(self.taxon, row, 1, 1, 2)
        self.add_fuzzy(f, row)
        row = self.rank_widgets(f, row + 1)
        set_combo(self.bottom, "genome")
        # the index lookup runs a moment after typing stops
        self.taxon.textChanged.disconnect(self.guess_top)
        self._typing = QTimer(self)
        self._typing.setSingleShot(True)
        self._typing.setInterval(350)
        self._typing.timeout.connect(self.guess_top)
        self.taxon.textChanged.connect(lambda *_: self._typing.start())
        self._matches = {}
        self.rep_name = QRadioButton(tr("gt_rep_name"))
        self.rep_quality = QRadioButton(tr("gt_rep_quality"))
        grp = QButtonGroup(self)
        grp.addButton(self.rep_name)
        grp.addButton(self.rep_quality)
        self.rep_name.setChecked(True)
        lab = QLabel(tr("gt_rep"))
        lab.setToolTip(tr("gt_rep_tip"))
        f.addWidget(lab, row, 0)
        f.addWidget(HelpButton("h_gt_rep"), row, 4)
        row += 1
        f.indent(row)
        f.addWidget(self.rep_name, row, 1)
        row += 1
        f.indent(row)
        f.addWidget(self.rep_quality, row, 1)
        row += 1
        self.datadir = PathEdit("dir")
        f.addWidget(QLabel(tr("datadir")), row, 0)
        f.addWidget(self.datadir, row, 1, 1, 3)
        f.addWidget(HelpButton("h_datadir"), row, 4)
        row += 1
        f.header(row, tr("gt_local"), "h_gt_local")
        row += 1
        gl = QGroupBox()
        ll = QVBoxLayout(gl)
        t = QLabel(tr("gt_local_text"))
        t.setWordWrap(True)
        t.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        ll.addWidget(t)
        self.local_info = QLabel()
        ll.addWidget(self.local_info)
        hl = QHBoxLayout()
        self.mirror = QComboBox()
        self.mirror.addItem(tr("gt_mirror_au"), "au")
        self.mirror.addItem(tr("gt_mirror_dk"), "dk")
        self.force = QCheckBox(tr("gt_force"))
        self.btn_local = QPushButton(tr("gt_local_btn"))
        self.btn_local.clicked.connect(self.update_local)
        hl.addWidget(QLabel(tr("gt_mirror")))
        hl.addWidget(self.mirror)
        hl.addStretch(1)
        hl.addWidget(self.force)
        hl.addWidget(self.btn_local)
        ll.addLayout(hl)
        f.addWidget(gl, row, 0, 1, 4)
        row += 1
        bl = QHBoxLayout()
        self.btn_fetch = QPushButton(tr("fetch"))
        self.btn_stop = QPushButton(tr("stop"))
        self.btn_stop.setEnabled(False)
        self.btn_fetch.clicked.connect(self.fetch)
        self.btn_stop.clicked.connect(self.runner.stop)
        bl.addStretch(1)
        bl.addWidget(self.btn_fetch)
        bl.addWidget(self.btn_stop)
        f.addLayout(bl, row, 0, 1, 4)
        f.setRowStretch(row + 1, 1)
        self.g1, self.g2 = g1, self.results_group()
        self.finish_layout(g1, self.g2)
        # progress of the index building (the GTDB page is locked meanwhile; the other pages stay usable)
        self.prog_box = QWidget()
        pl = QHBoxLayout(self.prog_box)
        pl.setContentsMargins(0, 0, 0, 0)
        self.prog_label = QLabel()
        self.prog = QProgressBar()
        self.prog.setRange(0, 100)
        self.btn_stop_local = QPushButton(tr("stop"))
        self.btn_stop_local.clicked.connect(self.runner.stop)
        pl.addWidget(self.prog_label)
        pl.addWidget(self.prog, 1)
        pl.addWidget(self.btn_stop_local)
        self.layout().insertWidget(0, self.prog_box)
        self.prog_box.hide()
        s = self.settings
        self.datadir.setText(s.value("gtdb/datadir", s.value("lpsn/datadir", os.path.join(ROOT, "data"))))
        set_combo(self.bottom, s.value("gtdb/bottom", "genome"))
        set_combo(self.mirror, s.value("gtdb/mirror", "au"))
        if s.value("gtdb/rep", "name") == "quality":
            self.rep_quality.setChecked(True)
        self.reload_results()
        self.after_run()
        self.datadir.edit.editingFinished.connect(self.reload_results)
        self.datadir.edit.editingFinished.connect(self.after_run)

    def save_settings(self):
        s = self.settings
        s.setValue("gtdb/datadir", self.datadir.text())
        s.setValue("gtdb/bottom", self.bottom.currentData())
        s.setValue("gtdb/mirror", self.mirror.currentData())
        s.setValue("gtdb/rep", "quality" if self.rep_quality.isChecked() else "name")

    def busy_buttons(self):
        return [self.btn_fetch, self.btn_local]

    def backend(self):
        if self._backend is None:
            try:
                self._backend = gtdb.GtdbBackend(self.datadir_path())
            except Exception:
                return None
        return self._backend

    def detect_rank(self, name):
        """Rank from the local index (all ranks, or the rank of the prefix g__ ...); without an index, from
        the prefix or the name's ending."""
        n = name.strip()
        if re.fullmatch(r"(GB_|RS_)?GC[AF]_\d+\.\d+", n):
            return "species"
        b = self.backend()
        if b is None:
            prank, bare = core.split_prefix(n)
            return prank or super().detect_rank(bare)
        try:
            hits = b.find(n)
        except Exception:
            hits = []
        ranks = {r for r, _ in hits}
        self._matches[n] = "several" if len(ranks) > 1 else [h[1] for h in hits]
        return ranks.pop() if len(ranks) == 1 else None

    def fuzzy_count(self, name, rank):
        b = self.backend()
        if b is None:
            return None
        try:
            return len(b.find(core.split_prefix(name)[1], True, rank))
        except Exception:
            return None

    def describe(self, name, rank):
        hits = self._matches.get(name.strip())
        if isinstance(hits, list) and len(hits) > 1:
            more = ", ".join(hits[:5]) + (", …" if len(hits) > 5 else "")
            return tr("gt_matches", rank_label(rank), len(hits), more)
        return rank_label(rank)

    def unknown_msg(self, names):
        several = [n for n in names if self._matches.get(n) == "several"]
        if several:
            return tr("gt_need_prefix", ", ".join(several))
        if self.backend() is None:
            return tr("rank_unknown", ", ".join(names))
        return tr("gt_not_found", ", ".join(names))

    def on_output(self, text):
        for m in re.finditer(r"\[\s*(\d+)%\] (download|index)[^\n]*", text):
            self.prog.setValue(int(m.group(1)))
            self.prog_label.setText(tr("gt_progress_dl" if m.group(2) == "download" else "gt_progress_ix"))
            self.prog.setFormat("%p%  " + m.group(0).split("] ", 1)[1][:80])

    def lock(self, on):
        self.g1.setEnabled(not on)
        self.g2.setEnabled(not on)
        self.prog_box.setVisible(on)
        if on:
            self.prog.setValue(0)
            self.prog_label.setText("")

    def after_run(self):
        if hasattr(self, "prog_box"):
            self.lock(False)
        info = gtdb.local_info(self.datadir_path())
        self.local_info.setText(tr("gt_local_info", info["version"], info["genomes"], info["date"])
                                if info else tr("gt_local_none"))
        if self._backend is not None:
            self._backend.con.close()
        self._backend = None
        self.guess_top()

    def fetch_args(self):
        top, bottom = self.top.currentData(), self.bottom.currentData()
        args = ["--datadir", self.datadir_path(), "fetch", "-t", self.taxon.text().strip(), "--bottom", bottom,
                "--rep", "quality" if self.rep_quality.isChecked() else "name"]
        if top and top != "?":
            args += ["--top", top]
        return args

    def fetch(self):
        if not gtdb.local_info(self.datadir_path()):
            QMessageBox.warning(self, "TG-hunter", tr("gt_local_none"))
            return
        if not self.check_ranks():
            return
        self.save_settings()
        self.start(self.fetch_args(), child_env())

    def update_local(self):
        if self.runner.running():
            QMessageBox.information(self, "TG-hunter", tr("running"))
            return
        if self._backend is not None:
            self._backend.con.close()
            self._backend = None
        args = ["--datadir", self.datadir_path(), "local", "--mirror", self.mirror.currentData()]
        if self.force.isChecked():
            args.append("--force")
        self.save_settings()
        self.start(args, child_env())
        self.lock(True)


class AccountDialog(QDialog):
    def __init__(self, user, pw, remember=True, parent=None):
        super().__init__(parent)
        self.setWindowTitle(tr("account_title"))
        lay = QGridLayout(self)
        t = QLabel(tr("account_text"))
        t.setWordWrap(True)
        t.setOpenExternalLinks(True)
        lay.addWidget(t, 0, 0, 1, 2)
        from lib.common import password_file
        self.user = QLineEdit(user)
        self.pw = QLineEdit(pw)
        self.pw.setEchoMode(QLineEdit.EchoMode.Password)
        self.remember = QCheckBox(tr("remember_pw"))
        self.remember.setToolTip(tr("remember_tip", password_file()))
        self.remember.setChecked(remember)
        lay.addWidget(QLabel(tr("email")), 1, 0)
        lay.addWidget(self.user, 1, 1)
        lay.addWidget(QLabel(tr("password")), 2, 0)
        lay.addWidget(self.pw, 2, 1)
        lay.addWidget(self.remember, 3, 1)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb, 4, 0, 1, 2)
        self.resize(460, 200)
        (self.pw if user else self.user).setFocus()

    def values(self):
        return self.user.text().strip(), self.pw.text(), self.remember.isChecked()


# ====================================================================================== result dialog
class ResultDialog(QDialog):
    def __init__(self, path, settings, parent=None, module="LPSN"):
        super().__init__(parent)
        self.settings = settings
        self.module = module
        self.prof = {"SeqCode": sc.SEQCODE, "GTDB": gtdb.GTDB}.get(module, core.LPSN)
        self.pre = module.lower()
        tp = {"SeqCode": "sc_", "GTDB": "gt_"}.get(module, "")
        self.tp = tp
        self.meta, self.nodes = core.load_result(path)
        self.deleted = set()
        # a normal window: can be maximised and minimised
        self.setWindowFlags(Qt.WindowType.Window | Qt.WindowType.WindowMinMaxButtonsHint |
                            Qt.WindowType.WindowCloseButtonHint)
        self.setWindowTitle(tr("dlg_title", "%s (%s → %s)" % (self.meta["top"], self.meta["top_rank"],
                                                               self.meta["bottom_rank"])).replace("LPSN", module))
        fit_to_screen(self, 1300, 800)
        self.sel = []
        self._busy = False

        left = QWidget()
        ll = QVBoxLayout(left)
        g = QGroupBox(tr(tp + "nom_title" if tp else "nom"))
        gl = QVBoxLayout(g)
        group_header(ll, g, "h_%snom" % tp)
        self.nom = {}
        for k in self.prof.nom_cats:
            cb = QCheckBox(tr(tp + "nom_" + k))
            cb.setChecked(True)
            cb.toggled.connect(self.refresh)
            gl.addWidget(cb)
            self.nom[k] = cb
        ll.addWidget(g)
        g = QGroupBox(tr(tp + "tax_title" if tp else "tax"))
        gl = QVBoxLayout(g)
        group_header(ll, g, "h_%stax" % tp)
        self.tax = {}
        for k in self.prof.tax_cats:
            cb = QCheckBox(tr(tp + "tax_" + k))
            cb.setChecked(True)
            cb.toggled.connect(self.refresh)
            gl.addWidget(cb)
            self.tax[k] = cb
        ll.addWidget(g)
        g = QGroupBox(tr("ranks"))
        gl = QGridLayout(g)
        group_header(ll, g, "h_dlg_ranks")
        present = core.ranks_in(self.nodes)
        self.r_top, self.r_bottom = QComboBox(), QComboBox()
        for r in present:
            self.r_top.addItem(rank_label(r), r)
            self.r_bottom.addItem(rank_label(r), r)
        self.r_bottom.setCurrentIndex(len(present) - 1)
        self.r_top.currentIndexChanged.connect(self.refresh)
        self.r_bottom.currentIndexChanged.connect(self.refresh)
        gl.addWidget(QLabel(tr("from")), 0, 0)
        gl.addWidget(self.r_top, 0, 1)
        gl.addWidget(QLabel(tr("to")), 1, 0)
        gl.addWidget(self.r_bottom, 1, 1)
        ll.addWidget(g)
        self.quality = None
        if module == "GTDB":
            g = QGroupBox(tr("gt_quality"))
            gl = QGridLayout(g)
            group_header(ll, g, "h_gt_quality")
            self.q_comp, self.q_cont = QDoubleSpinBox(), QDoubleSpinBox()
            for i, (w, lab, val) in enumerate(((self.q_comp, "gt_min_comp", 0), (self.q_cont, "gt_max_cont", 100))):
                w.setRange(0, 100)
                w.setDecimals(1)
                w.setValue(val)
                w.valueChanged.connect(self.refresh)
                gl.addWidget(QLabel(tr(lab)), i, 0)
                gl.addWidget(w, i, 1)
            gl.addWidget(QLabel(tr("gt_levels")), 2, 0, 1, 2)
            self.q_levels = {}
            for j, lv in enumerate(gtdb.ASSEMBLY_LEVELS):
                cb = QCheckBox(lv)
                cb.setChecked(True)
                cb.toggled.connect(self.refresh)
                cb.setStyleSheet("margin-left: 18px;")
                gl.addWidget(cb, 3 + j, 0, 1, 2)
                self.q_levels[lv] = cb
            r0 = 3 + len(gtdb.ASSEMBLY_LEVELS)
            gl.addWidget(QLabel(tr("gt_kinds")), r0, 0, 1, 2)
            self.q_kinds = {}
            for j, kd in enumerate(gtdb.KINDS):
                cb = QCheckBox(kd)
                cb.setChecked(True)
                cb.toggled.connect(self.refresh)
                cb.setStyleSheet("margin-left: 18px;")
                gl.addWidget(cb, r0 + 1 + j, 0, 1, 2)
                self.q_kinds[kd] = cb
            self.hide_empty = QCheckBox(tr("gt_hide_empty"))
            self.hide_empty.setToolTip(tr("gt_hide_empty_tip"))
            self.hide_empty.toggled.connect(self.refresh)
            gl.addWidget(self.hide_empty, r0 + 1 + len(gtdb.KINDS), 0, 1, 2)
            ll.addWidget(g)
            self.quality = True
        self.dedup = QCheckBox(tr("dedup"))
        self.dedup.setChecked(self.settings.value("lpsn/dedup", "false") == "true" and not tp)
        self.dedup.setVisible(not tp)                # the registry gives no link to the correct name
        self.dedup.setToolTip(tr("dedup_tip"))
        self.dedup.toggled.connect(self.refresh)
        if not tp:
            ll.addLayout(with_help(self.dedup, "h_dedup"))
        g = QGroupBox(tr("columns"))
        gl = QVBoxLayout(g)
        group_header(ll, g, "h_columns")
        saved = self.settings.value(self.pre + "/columns", "")
        chosen = saved.split(",") if saved else self.prof.default_columns
        self.cols = {}
        for key, header, _, _ in self.prof.columns:
            cb = QCheckBox(column_label(key, header, module))
            cb.setChecked(key in chosen)
            cb.toggled.connect(self.refresh)
            gl.addWidget(cb)
            self.cols[key] = cb
        ll.addWidget(g)
        ll.addStretch(1)
        scroll = QScrollArea()
        scroll.setWidget(left)
        scroll.setWidgetResizable(True)
        scroll.setMinimumWidth(240)

        right = QWidget()
        rl = QVBoxLayout(right)
        self.tree = QTreeWidget()
        self.tree.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        self.tree.setAlternatingRowColors(False)
        self.tree.setUniformRowHeights(True)
        self.tree.itemSelectionChanged.connect(self.select_children)
        self.tree.itemDoubleClicked.connect(self.open_lpsn)
        self.tree.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.tree.customContextMenuRequested.connect(self.menu)
        rl.addWidget(self.tree, 1)
        legend = QLabel(tr({"SeqCode": "sc_legend", "GTDB": "gt_legend"}.get(self.module, "legend")))
        legend.setWordWrap(True)
        rl.addWidget(legend)
        bl = QHBoxLayout()
        self.count = QLabel()
        b_del = QPushButton(tr("delete_rows"))
        b_del.clicked.connect(self.delete_rows)
        QShortcut(QKeySequence(Qt.Key.Key_Delete), self.tree, activated=self.delete_rows)
        b_res = QPushButton(tr("restore"))
        b_res.clicked.connect(self.restore)
        b_exp = QPushButton(tr("expand"))
        b_exp.clicked.connect(self.tree.expandAll)
        b_col = QPushButton(tr("collapse"))
        b_col.clicked.connect(self.tree.collapseAll)
        b_out = QPushButton(tr("export"))
        b_out.clicked.connect(self.export)
        b_close = QPushButton(tr("close"))
        b_close.clicked.connect(self.close)
        for w in (self.count,):
            bl.addWidget(w)
        bl.addStretch(1)
        for b in (b_exp, b_col, b_del, b_res, b_out, b_close):
            bl.addWidget(b)
        rl.addLayout(bl)

        split = QSplitter()
        split.addWidget(scroll)
        split.addWidget(right)
        split.setChildrenCollapsible(False)
        right.setMinimumWidth(300)
        split.setStretchFactor(1, 1)
        lay = QVBoxLayout(self)
        lay.addWidget(split)
        self.refresh()

    def quality_keep(self):
        if not self.quality:
            return None
        levels = [k for k, c in self.q_levels.items() if c.isChecked()]
        kinds = [k for k, c in self.q_kinds.items() if c.isChecked()]
        return gtdb.quality_filter(self.q_comp.value() or None,
                                   self.q_cont.value() if self.q_cont.value() < 100 else None,
                                   levels if len(levels) < len(self.q_levels) else None,
                                   kinds if len(kinds) < len(self.q_kinds) else None)

    def columns(self):
        return [k for k in self.prof.column_keys if self.cols[k].isChecked()]

    def refresh(self):
        top, bottom = self.r_top.currentData(), self.r_bottom.currentData()
        if ALL_RANKS.index(top) > ALL_RANKS.index(bottom):
            return
        self.sel = core.select(self.nodes, nom=[k for k, c in self.nom.items() if c.isChecked()],
                               tax=[k for k, c in self.tax.items() if c.isChecked()],
                               top_rank=top, bottom_rank=bottom, exclude=self.deleted,
                               renumber=True, dedup=self.dedup.isChecked(), profile=self.prof,
                               keep=self.quality_keep(),
                               hide_empty=bool(self.quality) and self.hide_empty.isChecked())
        cols = self.columns()
        ranks = [r for r in core.ranks_in(self.nodes)
                 if ALL_RANKS.index(top) <= ALL_RANKS.index(r) <= ALL_RANKS.index(bottom)]
        header, rows = core.table(self.sel, cols, ranks=ranks, code_key="new_code", profile=self.prof)
        labels = [header[0]] + [rank_label(r) for r in ranks] + \
                 [column_label(k, h, self.module) for k, h in zip(cols, header[1 + len(ranks):])]
        self.tree.clear()
        self.tree.setColumnCount(len(labels))
        self.tree.setHeaderLabels(labels)
        items = {}
        bold = QFont()
        bold.setBold(True)
        for n, row in zip(self.sel, rows):
            parent = self._parent_item(n, items)
            it = QTreeWidgetItem([str(x) for x in row])
            it.setData(0, Qt.ItemDataRole.UserRole, n["code"])
            if n.get("flag"):
                brush = QBrush(QColor("#" + core.FLAG_COLOR))
                for i in range(len(row)):
                    it.setBackground(i, brush)
                    it.setForeground(i, QBrush(QColor("#7a0000")))
                    it.setFont(i, bold)
                    it.setToolTip(i, tr("gt_flag_tip"))
            elif n.get("group"):
                brush = QBrush(QColor("#" + core.GROUP_COLORS[(n["group"] - 1) % len(core.GROUP_COLORS)]))
                for i in range(len(row)):
                    it.setBackground(i, brush)
                    it.setForeground(i, QBrush(QColor("#000000")))
                if n.get("group_head"):
                    for i in range(len(row)):
                        it.setFont(i, bold)
            if parent is None:
                self.tree.addTopLevelItem(it)
            else:
                parent.addChild(it)
            items[n["new_code"]] = it
        self.tree.expandAll()
        hdr = self.tree.header()
        hdr.setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
        for i in range(len(labels)):
            self.tree.resizeColumnToContents(i)
            if self.tree.columnWidth(i) > 350:
                self.tree.setColumnWidth(i, 350)
        groups = len({n["group"] for n in self.sel if n.get("group")})
        txt = tr("shown", len(self.sel), len(self.nodes), len(self.deleted), groups)
        self.count.setText(txt if self.module == "LPSN" else txt.rsplit(",", 1)[0].rsplit("，", 1)[0])
        self.settings.setValue(self.pre + "/columns", ",".join(cols))
        if self.module == "LPSN":
            self.settings.setValue("lpsn/dedup", "true" if self.dedup.isChecked() else "false")

    @staticmethod
    def _parent_item(n, items):
        code = n["new_code"]
        if code == "0":
            return None
        if "." in code:
            return items.get(code.rsplit(".", 1)[0])
        return items.get("0")

    def select_children(self):
        if self._busy:
            return
        self._busy = True
        try:
            def walk(it):
                for i in range(it.childCount()):
                    c = it.child(i)
                    c.setSelected(True)
                    walk(c)
            for it in self.tree.selectedItems():
                walk(it)
        finally:
            self._busy = False

    def delete_rows(self):
        codes = {it.data(0, Qt.ItemDataRole.UserRole) for it in self.tree.selectedItems()}
        if codes:
            self.deleted |= codes
            self.refresh()

    def restore(self):
        self.deleted.clear()
        self.refresh()

    def _node(self, it):
        code = it.data(0, Qt.ItemDataRole.UserRole)
        return next((n for n in self.sel if n["code"] == code), None)

    def open_lpsn(self, it, col=0):
        n = self._node(it)
        if n:
            url = n.get("url") if str(n.get("url", "")).startswith("http") else n.get("doi_link")
            if url:
                open_url(url)

    def menu(self, pos):
        it = self.tree.itemAt(pos)
        m = QMenu(self)
        if it:
            m.addAction(tr("open_page"), lambda: self.open_lpsn(it))
            n = self._node(it)
            if n and n.get("pub_doi"):
                m.addAction("DOI", lambda: open_url(n["pub_doi"]))
        m.addAction(tr("delete_rows"), self.delete_rows)
        m.exec(self.tree.viewport().mapToGlobal(pos))

    def export(self):
        name = re.sub(r"[^A-Za-z0-9._-]+", "_", self.meta["top"])
        start = os.path.join(self.settings.value("lpsn/outdir", os.path.expanduser("~")),
                             "%s_%s.tsv" % (self.module, name))
        path, flt = QFileDialog.getSaveFileName(self, tr("export"), start,
                                                "TSV (*.tsv);;Excel (*.xlsx)")
        if not path:
            return
        fmt = "xlsx" if (path.lower().endswith(".xlsx") or "xlsx" in flt) else "tsv"
        if not path.lower().endswith("." + fmt):
            path = os.path.splitext(path)[0] + "." + fmt
        try:
            n = core.export(self.sel, path, self.columns(), fmt, profile=self.prof)
        except ImportError:
            QMessageBox.warning(self, "TG-hunter", tr("need_openpyxl"))
            return
        except Exception as e:
            QMessageBox.warning(self, "TG-hunter", str(e))
            return
        self.settings.setValue("lpsn/outdir", os.path.dirname(path))
        QMessageBox.information(self, "TG-hunter", tr("exported", n, path))


# ====================================================================================== main window
# ====================================================================================== Identification page
class MarkdownDialog(QDialog):
    """Shows a DESCRIPTION.md file."""

    def __init__(self, title, text, parent=None):
        super().__init__(parent)
        from PySide6.QtWidgets import QTextBrowser
        self.setWindowTitle(title)
        self.setWindowFlags(Qt.WindowType.Window | Qt.WindowType.WindowMinMaxButtonsHint |
                            Qt.WindowType.WindowCloseButtonHint)
        fit_to_screen(self, 760, 640)
        lay = QVBoxLayout(self)
        b = QTextBrowser()
        b.setOpenExternalLinks(True)
        b.setMarkdown(text)
        lay.addWidget(b)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Close)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)


def pastel(i):
    """i-th of many well distinguishable light colours (golden-angle hues, two lightness levels)."""
    c = QColor()
    c.setHslF(((i * 0.618033988749895) % 1.0), 0.75 if i % 2 else 0.6, 0.86 if (i // 2) % 2 else 0.8)
    return c.name()


def table_rows(table, with_header=True):
    """Text of a QTableWidget: [header] + rows."""
    rows = []
    if with_header and table.horizontalHeader().isVisible():
        rows.append([table.horizontalHeaderItem(c).text() if table.horizontalHeaderItem(c) else ""
                     for c in range(table.columnCount()) if not table.isColumnHidden(c)])
    for r in range(table.rowCount()):
        if table.isRowHidden(r):
            continue
        rows.append([table.item(r, c).text() if table.item(r, c) else "" for c in range(table.columnCount())
                     if not table.isColumnHidden(c)])
    while rows and not any(rows[-1]):
        rows.pop()
    return rows


def save_table_as(parent, table, default):
    """'Save as…': the table as CSV or TSV."""
    p, flt = QFileDialog.getSaveFileName(parent, "", default, "CSV (*.csv);;TSV (*.tsv)")
    if not p:
        return
    import csv as _csv
    tsv = p.lower().endswith(".tsv") or (flt.startswith("TSV") and not p.lower().endswith(".csv"))
    if not os.path.splitext(p)[1]:
        p += ".tsv" if tsv else ".csv"
    with open(p, "w", newline="", encoding="utf-8") as f:
        w = _csv.writer(f, delimiter="\t" if tsv else ",")
        for r in table_rows(table):
            w.writerow(r)


def export_table_xlsx(parent, table, default):
    """'Export…': the table as an Excel file with its colours and bold text."""
    p, _ = QFileDialog.getSaveFileName(parent, "", os.path.splitext(default)[0] + ".xlsx", "Excel (*.xlsx)")
    if not p:
        return
    if not p.lower().endswith(".xlsx"):
        p += ".xlsx"
    try:
        from openpyxl import Workbook
        from openpyxl.styles import Font, PatternFill
    except ImportError:
        QMessageBox.warning(parent, "TG-hunter", "openpyxl is needed (pip install openpyxl)")
        return
    wb = Workbook()
    ws = wb.active
    out = 1
    cols = [c for c in range(table.columnCount()) if not table.isColumnHidden(c)]
    if table.horizontalHeader().isVisible():
        for k, c in enumerate(cols):
            h = table.horizontalHeaderItem(c)
            ws.cell(1, k + 1, h.text() if h else "").font = Font(bold=True)
        out = 2
    for r in range(table.rowCount()):
        if table.isRowHidden(r):
            continue
        for k, c in enumerate(cols):
            it = table.item(r, c)
            if it is None:
                continue
            v = it.text()
            try:
                v = float(v) if re.fullmatch(r"-?\d+(\.\d+)?", v) else v
            except ValueError:
                pass
            cell = ws.cell(out, k + 1, v)
            if it.font().bold():
                cell.font = Font(bold=True)
            bg = it.background()
            if bg.style() != Qt.BrushStyle.NoBrush:
                cell.fill = PatternFill("solid", fgColor=bg.color().name()[1:].upper())
        out += 1
    for k, c in enumerate(cols, 1):
        ws.column_dimensions[ws.cell(1, k).column_letter].width = min(45, max(10, table.columnWidth(c) // 7))
    wb.save(p)


def table_buttons(parent, table, default):
    """'Save as…' and 'Export…' buttons for a table."""
    a = QPushButton(tr("id_save_as"))
    a.clicked.connect(lambda: save_table_as(parent, table, default()))
    b = QPushButton(tr("id_export"))
    b.clicked.connect(lambda: export_table_xlsx(parent, table, default()))
    return a, b


class GenomeListDialog(QDialog):
    """Genomes checked in step 2 (all, or one batch = analysis): sortable, filterable, save / export."""
    COLS = [("accession", "Accession"), ("organism", "Organism"), ("strain", "Strain"),
            ("type_material", "Type material"), ("assembly_level", "Assembly level"), ("mag", "MAG"),
            ("release_date", "Release date"), ("status", "16S"), ("16S_length", "16S length (bp)"),
            ("copies", "16S copies"), ("file", "Kept file"), ("in_gtdb", "Now in GTDB"), ("checked", "Checked"),
            ("first_analysis", "Downloaded first by"), ("analyses", "Used by")]

    def __init__(self, datadir, batch=None, parent=None):
        super().__init__(parent)
        from PySide6.QtWidgets import QTableWidget, QTableWidgetItem
        self.datadir, self.batch = datadir, batch
        self.setWindowTitle(tr("id_genomes_title", batch or tr("id_all_batches")))
        self.setWindowFlags(Qt.WindowType.Window | Qt.WindowType.WindowMinMaxButtonsHint |
                            Qt.WindowType.WindowCloseButtonHint)
        fit_to_screen(self, 1300, 760)
        rows = [r for r in nearest.read_genome_info(datadir).values()
                if not batch or batch in ((r.get("analyses") or r.get("first_analysis") or "").split(",") or [""])
                or (batch == "(unknown)" and not (r.get("analyses") or r.get("first_analysis")))]
        lay = QVBoxLayout(self)
        top = QHBoxLayout()
        top.addWidget(QLabel(tr("id_filter")))
        self.filter = QLineEdit()
        top.addWidget(self.filter, 1)
        self.only16 = QCheckBox(tr("id_only16s"))
        self.only16.toggled.connect(self.apply_filter)
        self.onlykept = QCheckBox(tr("id_onlykept"))
        self.onlykept.toggled.connect(self.apply_filter)
        top.addWidget(self.only16)
        top.addWidget(self.onlykept)
        self.count = QLabel()
        top.addWidget(self.count)
        lay.addLayout(top)
        t = self.table = QTableWidget(len(rows), len(self.COLS))
        t.setHorizontalHeaderLabels([c[1] for c in self.COLS])
        t.verticalHeader().setVisible(False)
        t.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        for i, r in enumerate(rows):
            for j, (k, _) in enumerate(self.COLS):
                v = r.get(k) or ""
                it = QTableWidgetItem()
                if k in ("16S_length", "copies") and str(v).isdigit():
                    it.setData(Qt.ItemDataRole.DisplayRole, int(v))
                else:
                    it.setText(str(v))
                if k == "status" and v != "extracted":
                    it.setForeground(QBrush(QColor("#a94442")))
                t.setItem(i, j, it)
        t.setSortingEnabled(True)
        t.resizeColumnsToContents()
        for c in range(t.columnCount()):
            t.setColumnWidth(c, min(t.columnWidth(c), 300))
        lay.addWidget(t, 1)
        bl = QHBoxLayout()
        bf = QPushButton(tr("id_folder"))
        bf.clicked.connect(lambda: open_url(QUrl.fromLocalFile(nearest.genome_dir(datadir)).toString()))
        bl.addWidget(bf)
        bl.addStretch(1)
        for b in table_buttons(self, t, lambda: os.path.join(
                os.path.expanduser("~"), "genomes_%s.csv" % (batch or "all"))):
            bl.addWidget(b)
        bc = QPushButton(tr("close"))
        bc.clicked.connect(self.reject)
        bl.addWidget(bc)
        lay.addLayout(bl)
        self.apply_filter()

    def apply_filter(self):
        f = self.filter.text().strip().lower()
        cols = [c[0] for c in self.COLS]
        n = 0
        for r in range(self.table.rowCount()):
            txt = " ".join(self.table.item(r, c).text().lower() for c in range(self.table.columnCount())
                           if self.table.item(r, c))
            ok = (not f or f in txt)
            if self.only16.isChecked():
                ok = ok and self.table.item(r, cols.index("status")).text() == "extracted"
            if self.onlykept.isChecked():
                ok = ok and bool(self.table.item(r, cols.index("file")).text())
            self.table.setRowHidden(r, not ok)
            n += ok
        self.count.setText(tr("id_shown", n, self.table.rowCount()))


class IdentResultDialog(QDialog):
    """Round 1 / 2 result files (CSV) as tables; in round 1 the rows of the same species in the library
    regions get the same colour (colours are reused between inputs)."""

    def __init__(self, folder, parent=None, prefer="round1"):
        super().__init__(parent)
        from PySide6.QtWidgets import QTableWidget, QTableWidgetItem
        self.QTableWidgetItem = QTableWidgetItem
        self.an = nearest.Analysis.load(folder)
        self.folder = folder
        self.setWindowTitle(tr("id_res_title", self.an.state["prefix"]))
        self.setWindowFlags(Qt.WindowType.Window | Qt.WindowType.WindowMinMaxButtonsHint |
                            Qt.WindowType.WindowCloseButtonHint)
        fit_to_screen(self, 1400, 820)
        lay = QVBoxLayout(self)
        top = QHBoxLayout()
        top.addWidget(QLabel(tr("id_show")))
        self.files = QComboBox()
        for f in self.an.state["files"]:
            if f["file"].endswith(".csv"):
                self.files.addItem(f["file"], f["file"])
        idx = [i for i in range(self.files.count()) if prefer in self.files.itemData(i)]
        self.files.setCurrentIndex(idx[-1] if idx else self.files.count() - 1)
        self.files.currentIndexChanged.connect(self.load)
        top.addWidget(self.files, 1)
        bo = QPushButton(tr("id_open_csv"))
        bo.clicked.connect(lambda: open_url(QUrl.fromLocalFile(self.current()).toString()))
        self.table = None
        bf = QPushButton(tr("id_folder"))
        bf.clicked.connect(lambda: open_url(QUrl.fromLocalFile(self.folder).toString()))
        top.addWidget(bo)
        top.addWidget(bf)
        lay.addLayout(top)
        self.table = QTableWidget()
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.verticalHeader().setVisible(False)
        self.table.horizontalHeader().setVisible(False)
        lay.addWidget(self.table, 1)
        bl = QHBoxLayout()
        bl.addStretch(1)
        for b in table_buttons(self, self.table, lambda: os.path.join(os.path.expanduser("~"),
                                                                       self.files.currentData() or "results.csv")):
            bl.addWidget(b)
        bc = QPushButton(tr("close"))
        bc.clicked.connect(self.reject)
        bl.addWidget(bc)
        lay.addLayout(bl)
        self.load()

    def current(self):
        return os.path.join(self.folder, self.files.currentData() or "")

    def load(self):
        import csv as _csv
        path = self.current()
        if not os.path.isfile(path):
            return
        with open(path, encoding="utf-8") as f:
            rows = list(_csv.reader(f))
        width = max((len(r) for r in rows), default=1)
        t = self.table
        t.clear()
        t.setRowCount(len(rows))
        t.setColumnCount(width)
        bold = QFont()
        bold.setBold(True)
        colors, region_cols, in_hits = {}, [], False
        for i, r in enumerate(rows):
            if not r:
                colors, in_hits = {}, False        # new input: colours start again
                continue
            head = r[0]
            if head == "Rank" or head == "Accession":
                in_hits = head == "Rank"
                region_cols = [c for c in range(1, len(r)) if r[c].endswith(" species")]
            for c, v in enumerate(r):
                it = self.QTableWidgetItem(v)
                if head.startswith(("Input:", "Inputs:")) or head in ("Rank", "Accession"):
                    it.setFont(bold)
                    it.setBackground(QBrush(QColor("#eef2f7")))
                elif head == "Conclusion":
                    it.setFont(bold)
                    it.setForeground(QBrush(QColor("#1d4f91")))
                t.setItem(i, c, it)
            if in_hits and head.isdigit():
                for c0 in region_cols:
                    sp = (r[c0] if c0 < len(r) else "").replace(" (T)", "").strip()
                    if not sp:
                        continue
                    if sp not in colors:
                        colors[sp] = pastel(sum(1 for x in colors.values() if x)) \
                            if self.repeated(rows, i, sp, region_cols) else None
                    col = colors[sp]
                    if col:
                        for c in range(c0, min(c0 + 4, width)):
                            if t.item(i, c):
                                t.item(i, c).setBackground(QBrush(QColor(col)))
        t.resizeColumnsToContents()
        for c in range(width):
            t.setColumnWidth(c, min(t.columnWidth(c), 320))

    @staticmethod
    def repeated(rows, i, sp, region_cols):
        """Only species found in more than one library region of the block get a colour."""
        seen = set()
        j = i
        while j > 0 and rows[j - 1] and rows[j - 1][0] != "Rank":
            j -= 1
        k = j
        while k < len(rows) and rows[k]:
            for n, c0 in enumerate(region_cols):
                if c0 < len(rows[k]) and rows[k][c0].replace(" (T)", "").strip() == sp:
                    seen.add(n)
            k += 1
        return len(seen) > 1


class OverlapDialog(QDialog):
    """Pairs of inputs sorted by overlap, heat map of the matrix, export, merging for round 2."""

    def __init__(self, folder, threshold, parent=None):
        super().__init__(parent)
        from PySide6.QtWidgets import QTableWidget, QTableWidgetItem
        self.QTableWidgetItem = QTableWidgetItem
        self.an = nearest.Analysis.load(folder)
        self.mats = self.an.state.get("overlap")
        self.setWindowTitle(tr("id_merge_title", self.an.state["prefix"]))
        self.setWindowFlags(Qt.WindowType.Window | Qt.WindowType.WindowMinMaxButtonsHint |
                            Qt.WindowType.WindowCloseButtonHint)
        fit_to_screen(self, 1200, 760)
        lay = QVBoxLayout(self)
        th = QHBoxLayout()
        th.addWidget(QLabel(tr("id_threshold")))
        self.thr = QComboBox()
        for v in nearest.OVERLAP_LEVELS:
            self.thr.addItem("%d %%" % v, v)
        set_combo(self.thr, threshold)
        self.thr.currentIndexChanged.connect(self.fill_pairs)
        th.addWidget(self.thr)
        th.addStretch(1)
        lay.addLayout(th)
        sp = QSplitter(Qt.Orientation.Horizontal)
        left = QWidget()
        ll = QVBoxLayout(left)
        ll.addWidget(QLabel(tr("id_pairs")))
        self.pairs = QTableWidget()
        self.pairs.setColumnCount(4)
        self.pairs.setHorizontalHeaderLabels(tr("id_pair_cols").split("|"))
        self.pairs.verticalHeader().setVisible(False)
        self.pairs.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        ll.addWidget(self.pairs, 1)
        right = QWidget()
        rl = QVBoxLayout(right)
        rl.addWidget(QLabel(tr("id_heatmap")))
        self.heat = QTableWidget()
        self.heat.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        rl.addWidget(self.heat, 1)
        sp.addWidget(left)
        sp.addWidget(right)
        lay.addWidget(sp, 1)
        bl = QHBoxLayout()
        be = QPushButton(tr("id_export_matrix"))
        be.clicked.connect(self.export_matrix)
        bi = QPushButton(tr("id_export_image"))
        bi.clicked.connect(self.export_image)
        bm = QPushButton(tr("id_merge_sel"))
        bm.clicked.connect(self.merge)
        bc = QPushButton(tr("close") if "close" in TEXT else "Close")
        bc.clicked.connect(self.reject)
        bl.addWidget(be)
        bl.addWidget(bi)
        bl.addStretch(1)
        bl.addWidget(bm)
        bl.addWidget(bc)
        lay.addLayout(bl)
        self.fill_heat()
        self.fill_pairs()

    def fill_pairs(self):
        pairs = nearest.overlap_pairs(self.mats, self.thr.currentData())
        self.pairs.setRowCount(len(pairs))
        for i, (a, b, v, lib) in enumerate(pairs):
            it = self.QTableWidgetItem(a)
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            it.setCheckState(Qt.CheckState.Checked)
            self.pairs.setItem(i, 0, it)
            for c, x in enumerate((b, "%.1f" % v, lib), 1):
                self.pairs.setItem(i, c, self.QTableWidgetItem(x))
        self.pairs.resizeColumnsToContents()

    def fill_heat(self):
        ids, m = self.mats["ids"], self.mats["matrix"]
        h = self.heat
        h.setRowCount(len(ids))
        h.setColumnCount(len(ids))
        h.setHorizontalHeaderLabels(ids)
        h.setVerticalHeaderLabels(ids)
        for i in range(len(ids)):
            for j in range(len(ids)):
                v = m[i][j]
                it = self.QTableWidgetItem("%.0f" % v)
                it.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                k = v / 100.0
                it.setBackground(QBrush(QColor(255, int(255 - 175 * k), int(255 - 205 * k))))
                h.setItem(i, j, it)
        h.resizeColumnsToContents()

    def export_matrix(self):
        p, _ = QFileDialog.getSaveFileName(self, "", os.path.join(self.an.folder, self.an.state["prefix"] +
                                                                  "_overlap_matrix.tsv"), "TSV (*.tsv)")
        if p:
            ids, m = self.mats["ids"], self.mats["matrix"]
            with open(p, "w") as f:
                f.write("\t" + "\t".join(ids) + "\n")
                for i, a in enumerate(ids):
                    f.write(a + "\t" + "\t".join("%.1f" % v for v in m[i]) + "\n")

    def export_image(self):
        p, _ = QFileDialog.getSaveFileName(self, "", os.path.join(self.an.folder, self.an.state["prefix"] +
                                                                  "_overlap_heatmap.png"), "PNG (*.png)")
        if p:
            self.heat.grab().save(p)

    def merge(self):
        chosen = []
        for i in range(self.pairs.rowCount()):
            if self.pairs.item(i, 0).checkState() == Qt.CheckState.Checked:
                chosen.append((self.pairs.item(i, 0).text(), self.pairs.item(i, 1).text()))
        groups = nearest.merge_groups(self.an, chosen)
        warn = self.an.state.get("group_warnings") or {}
        QMessageBox.information(self, "TG-hunter", tr("id_merged", "\n".join(
            "%d: %s" % (i, ", ".join(g)) for i, g in enumerate(groups, 1))) +
            ("\n\n" + "\n".join("%s: %s" % kv for kv in warn.items()) if warn else ""))
        self.accept()


class AutoGrowEdit(QPlainTextEdit):
    """Text box showing at least 3 and at most 10 lines; grows with its content, then scrolls."""
    MIN_LINES, MAX_LINES = 3, 10

    def __init__(self):
        super().__init__()
        self.setFont(fixed_font())
        self.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.textChanged.connect(self.fit)
        self.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
        self.fit()

    def fit(self):
        n = max(self.MIN_LINES, min(self.MAX_LINES, self.document().blockCount()))
        fm = self.fontMetrics()
        m = self.contentsMargins()
        h = n * fm.lineSpacing() + 2 * int(self.document().documentMargin()) + m.top() + m.bottom() + 10
        if self.horizontalScrollBar().isVisible():
            h += self.horizontalScrollBar().sizeHint().height()
        self.setFixedHeight(h)


class IdentTab(BaseTab):
    module, cli, script = "Identification", "nearest", "TGH_Nearest.py"

    def __init__(self, settings):
        super().__init__()
        self.init_base(settings)
        self.fuzzy = None
        self._next = None
        left = QWidget()
        lv = QVBoxLayout(left)
        lv.setContentsMargins(0, 0, 0, 0)
        sub = QLabel(tr("id_subtitle"))
        sub.setWordWrap(True)
        sub.setStyleSheet("color: gray;")
        lv.addWidget(sub)
        dl = QHBoxLayout()
        self.datadir = PathEdit("dir")
        dl.addWidget(QLabel(tr("datadir")))
        dl.addWidget(self.datadir, 1)
        dl.addWidget(HelpButton("h_datadir"))
        lv.addLayout(dl)

        # ---- 1. local database
        g1 = QGroupBox(tr("id_local"))
        g1.setStyleSheet("QGroupBox { font-weight: 600; } QGroupBox * { font-weight: normal; }")
        f = self.form(g1)
        row = 0
        self.input = AutoGrowEdit()
        self.input.setPlaceholderText(tr("id_input_ph"))
        self.input.setMinimumWidth(280)
        self.input._grow = True
        ib = QVBoxLayout()
        b1 = QPushButton(tr("id_choose"))
        b1.clicked.connect(self.choose_files)
        b1b = QPushButton(tr("id_choose_dir"))
        b1b.clicked.connect(self.choose_folder)
        b2 = QPushButton(tr("id_clear"))
        b2.clicked.connect(self.input.clear)
        ib.addWidget(b1)
        ib.addWidget(b1b)
        ib.addWidget(b2)
        ib.addStretch(1)
        f.addWidget(QLabel(tr("id_input")), row, 0)
        f.addWidget(self.input, row, 1, 1, 2)
        f.addLayout(ib, row, 3)
        f.addWidget(HelpButton("h_id_input"), row, 4)
        row += 1
        self.libs = QListWidget()
        self.libs.setMinimumWidth(220)
        lb = QVBoxLayout()
        b3 = QPushButton(tr("id_add_lib"))
        b3.clicked.connect(self.add_library)
        b4 = QPushButton(tr("id_desc"))
        b4.clicked.connect(self.show_description)
        self.btn_build_lib = QPushButton(tr("id_build_lib"))
        self.btn_build_lib.clicked.connect(self.build_library)
        lb.addWidget(self.btn_build_lib)
        lb.addWidget(b3)
        lb.addWidget(b4)
        lb.addStretch(1)
        f.addWidget(QLabel(tr("id_libs")), row, 0)
        f.addWidget(self.libs, row, 1, 1, 2)
        f.addLayout(lb, row, 3)
        f.addWidget(HelpButton("h_id_libs"), row, 4)
        row += 1
        self.thr1, self.mat1 = self.merge_row(f, row)
        row += 1
        b = QHBoxLayout()
        self.btn_fetch = QPushButton(tr("id_run"))
        self.btn_fetch.clicked.connect(self.fetch)
        self.btn_stop = QPushButton(tr("stop"))
        self.btn_stop.setEnabled(False)
        self.btn_stop.clicked.connect(self.runner.stop)
        b.addStretch(1)
        b.addWidget(self.btn_fetch)
        b.addWidget(self.btn_stop)
        f.addLayout(b, row, 0, 1, 4)
        lv.addWidget(g1)

        # ---- 2. NCBI recently submitted genomes
        g2 = QGroupBox(tr("id_ncbi"))
        g2.setStyleSheet("QGroupBox { font-weight: 600; } QGroupBox * { font-weight: normal; }")
        f = self.form(g2)
        row = 0
        note = QLabel(tr("id_round2_note"))
        note.setStyleSheet("color: gray;")
        f.addWidget(note, row, 0, 1, 3)
        f.addWidget(HelpButton("h_id_round2"), row, 4)
        row += 1
        self.strict = QCheckBox(tr("id_strict"))
        f.addWidget(self.strict, row, 0)
        row += 1
        self.keep = QCheckBox(tr("id_keep"))
        f.addWidget(self.keep, row, 0)
        row += 1
        self.thr2, self.mat2 = self.merge_row(f, row)
        row += 1
        self.blast = PathEdit("dir")
        self.blast.edit.setPlaceholderText(tr("id_blast_ph"))
        f.addWidget(QLabel(tr("id_blast")), row, 0)
        f.addWidget(self.blast, row, 1, 1, 3)
        f.addWidget(HelpButton("h_id_blast"), row, 4)
        row += 1
        b = QHBoxLayout()
        self.btn_round2 = QPushButton(tr("id_round2"))
        self.btn_round2.clicked.connect(self.round2)
        self.btn_stop2 = QPushButton(tr("stop"))
        self.btn_stop2.setEnabled(False)
        self.btn_stop2.clicked.connect(self.runner.stop)
        b.addStretch(1)
        b.addWidget(self.btn_round2)
        b.addWidget(self.btn_stop2)
        f.addLayout(b, row, 0, 1, 4)
        lv.addWidget(g2)

        # ---- automatic search of related taxa (other pages): button, options centred below
        ga = QHBoxLayout()
        ga.addStretch(1)
        self.btn_auto = QPushButton(tr("id_auto"))
        self.btn_auto.clicked.connect(self.auto_search)
        ga.addWidget(self.btn_auto)
        ga.addWidget(HelpButton("h_id_auto"))
        ga.addStretch(1)
        lv.addLayout(ga)
        go = QHBoxLayout()
        go.addStretch(1)
        self.auto = {}
        for k, label in (("gtdb", "GTDB"), ("lpsn", "LPSN"), ("seqcode", "SeqCode"), ("ncbi", tr("id_auto_ncbi"))):
            cb = QCheckBox(label)
            cb.setChecked(True)
            self.auto[k] = cb
            go.addWidget(cb)
        go.addStretch(1)
        lv.addLayout(go)
        self.auto_for = QLabel(tr("id_auto_pick"))
        self.auto_for.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.auto_for.setStyleSheet("color: gray;")
        lv.addWidget(self.auto_for)
        lv.addStretch(1)

        self.g1, self.g2 = left, self.ident_results_group()
        self.finish_layout(left, self.g2)
        s = self.settings
        self.datadir.setText(s.value("ident/datadir", s.value("lpsn/datadir", os.path.join(ROOT, "data"))))
        self.blast.setText(s.value("ident/blast", ""))
        self.strict.setChecked(s.value("ident/strict", "false") == "true")
        self.keep.setChecked(s.value("ident/keep", "false") == "true")
        set_combo(self.thr1, int(s.value("ident/threshold", 75)))
        set_combo(self.thr2, int(s.value("ident/threshold2", 75)))
        self.mat1.setChecked(s.value("ident/matrix", "false") == "true")
        self.mat2.setChecked(s.value("ident/matrix2", "false") == "true")
        self.input.setPlainText(s.value("ident/input", ""))
        self.fill_libraries()
        self.reload_results()
        self.datadir.edit.editingFinished.connect(lambda: (self.fill_libraries(), self.reload_results()))

    def merge_row(self, f, row):
        thr = QComboBox()
        for v in nearest.OVERLAP_LEVELS:
            thr.addItem("%d %%" % v, v)
        mat = QCheckBox(tr("id_matrix"))
        f.addWidget(QLabel(tr("id_merge_label")), row, 0)
        f.addWidget(thr, row, 1)
        f.addWidget(mat, row, 2)
        f.addWidget(HelpButton("h_id_merge"), row, 4)
        return thr, mat

    # ---- settings
    def save_settings(self):
        s = self.settings
        s.setValue("ident/datadir", self.datadir.text())
        s.setValue("ident/blast", self.blast.text())
        s.setValue("ident/strict", "true" if self.strict.isChecked() else "false")
        s.setValue("ident/keep", "true" if self.keep.isChecked() else "false")
        s.setValue("ident/threshold", self.thr1.currentData())
        s.setValue("ident/threshold2", self.thr2.currentData())
        s.setValue("ident/matrix", "true" if self.mat1.isChecked() else "false")
        s.setValue("ident/matrix2", "true" if self.mat2.isChecked() else "false")
        txt = self.input.toPlainText()
        s.setValue("ident/input", txt if len(txt) < 200000 else "")
        s.setValue("ident/libs", json.dumps(self.checked_libraries()))

    # ---- input and libraries
    def choose_files(self):
        ps, _ = QFileDialog.getOpenFileNames(self, "", self.settings.value("ident/lastdir", os.path.expanduser("~")),
                                             "FASTA / tables (*.fna *.fa *.fasta *.fas *.fsa *.gz *.txt *.tsv *.csv);;"
                                             "All files (*)")
        if ps:
            self.settings.setValue("ident/lastdir", os.path.dirname(ps[0]))
            text = self.input.toPlainText().rstrip("\n")
            have = set(text.splitlines())
            add = [p for p in ps if p not in have]
            self.input.setPlainText((text + "\n" if text else "") + "\n".join(add))

    def choose_folder(self):
        p = QFileDialog.getExistingDirectory(self, "", self.settings.value("ident/lastdir", os.path.expanduser("~")))
        if p:
            self.settings.setValue("ident/lastdir", p)
            text = self.input.toPlainText().rstrip("\n")
            if p not in text.splitlines():
                self.input.setPlainText((text + "\n" if text else "") + p)

    def library_folders(self):
        extra = json.loads(self.settings.value("ident/extra_libs", "[]") or "[]")
        return ssu16s.find_libraries(os.path.join(self.datadir_path(), "databases", "16S"), *extra)

    def fill_libraries(self):
        checked = json.loads(self.settings.value("ident/libs", "null") or "null")
        self.libs.clear()
        for lib in self.library_folders():
            try:
                m = ssu16s.manifest(lib)
            except Exception:
                continue
            it = QListWidgetItem("%s %s (%s)" % (m.get("source"), m.get("version"), "{:,}".format(m.get("count", 0))))
            it.setData(Qt.ItemDataRole.UserRole, lib)
            it.setToolTip("%s\n%s sequences, built %s" % (lib, "{:,}".format(m.get("count", 0)), m.get("date", "")))
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            on = checked is None or ssu16s.same_path_key(lib) in {ssu16s.same_path_key(x) for x in checked}
            it.setCheckState(Qt.CheckState.Checked if on else Qt.CheckState.Unchecked)
            self.libs.addItem(it)
        if not self.libs.count():
            it = QListWidgetItem(tr("id_no_lib").split("\n")[0])
            it.setToolTip(tr("id_no_lib"))
            self.libs.addItem(it)
        n = max(1, min(5, self.libs.count()))
        row = self.libs.sizeHintForRow(0) if self.libs.count() else self.libs.fontMetrics().height() + 4
        self.libs.setFixedHeight(n * row + 2 * self.libs.frameWidth() + 2)
        self.libs.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded if self.libs.count() > 5
                                             else Qt.ScrollBarPolicy.ScrollBarAlwaysOff)

    def checked_libraries(self):
        out = []
        for i in range(self.libs.count()):
            it = self.libs.item(i)
            if it.data(Qt.ItemDataRole.UserRole) and it.checkState() == Qt.CheckState.Checked:
                out.append(it.data(Qt.ItemDataRole.UserRole))
        return out

    def build_library(self):
        if self.runner.running():
            QMessageBox.information(self, "TG-hunter", tr("running"))
            return
        dlg = BuildLibraryDialog(self, self.settings)
        if dlg.exec() != QDialog.DialogCode.Accepted or not dlg.jobs:
            return
        self._lib_jobs, self._lib_done = list(dlg.jobs), []
        self.next_library()

    def next_library(self):
        """Build the next library of the queue (one after the other)."""
        job = self._lib_jobs.pop(0)
        self._lib_current = {"gtdb": "GTDB", "ncbi": "NCBI", "ltp": "LTPlus"}.get(job[0]) or \
            (job[job.index("--name") + 1] if "--name" in job else tr("bl_custom"))
        args = ["--datadir", self.datadir_path()]
        if self.blast.text():
            args += ["--blast-bin", self.blast.text()]
        args += job
        self._next = "build16s"
        argv = script_cmd("build16s", "TGH_Build16S.py") + args
        self._shown = "python3 TGH_Build16S.py " + " ".join(quote(a) for a in args)
        for b in self.busy_buttons():
            b.setEnabled(False)
        self.btn_stop.setEnabled(True)
        self.timer.start()
        self.runner.start(argv, child_env(), self._shown)

    def add_library(self):
        p = QFileDialog.getExistingDirectory(self, "", self.datadir_path())
        if not p:
            return
        if not ssu16s.find_libraries(p):
            QMessageBox.warning(self, "TG-hunter", tr("id_no_lib"))
            return
        extra = json.loads(self.settings.value("ident/extra_libs", "[]") or "[]")
        before = {ssu16s.same_path_key(x) for x in self.library_folders()}
        new = [x for x in ssu16s.find_libraries(p) if ssu16s.same_path_key(x) not in before]
        if not new:
            QMessageBox.information(self, "TG-hunter", tr("id_lib_known"))
            return
        if ssu16s.same_path_key(p) not in {ssu16s.same_path_key(x) for x in extra}:
            extra.append(os.path.normpath(p))
        self.settings.setValue("ident/extra_libs", json.dumps(extra))
        self.save_settings()
        self.fill_libraries()

    def show_description(self):
        it = self.libs.currentItem()
        lib = it.data(Qt.ItemDataRole.UserRole) if it else None
        if not lib:
            QMessageBox.information(self, "TG-hunter", tr("no_selection"))
            return
        from lib import describe
        text = describe.read(lib)
        if text is None:
            try:
                describe.describe_16s(lib)
                text = describe.read(lib)
            except Exception as e:
                text = str(e)
        MarkdownDialog(os.path.basename(lib), text or "", self).exec()

    # ---- running
    def input_path(self):
        return os.path.join(self.datadir_path(), "results", "Identification", ".input", "input.txt")

    def common_args(self):
        a = ["--datadir", self.datadir_path()]
        if self.blast.text():
            a += ["--blast-bin", self.blast.text()]
        return a

    def fetch_args(self, write=False):
        args = self.common_args() + ["run", "-T", self.input_path()]
        if write:
            os.makedirs(os.path.dirname(self.input_path()), exist_ok=True)
            with open(self.input_path(), "w", encoding="utf-8") as fh:
                fh.write(self.input.toPlainText().strip() + "\n")
        for lib in self.checked_libraries():
            args += ["-l", lib]
        return args

    def command_text(self, args):
        return "python3 %s " % self.script + " ".join(quote(a) for a in args)

    def busy_buttons(self):
        return [self.btn_fetch, self.btn_round2, self.btn_auto]

    def start(self, args, env):
        self._before = {os.path.basename(d) for d in nearest.list_analyses(self.datadir_path())}
        self.btn_stop2.setEnabled(True)
        super().start(args, env)

    def on_finished(self, rc, stopped):
        self.btn_stop2.setEnabled(False)
        self._last_rc, self._last_stopped = rc, stopped
        super().on_finished(rc, stopped)

    def fetch(self):
        if self.runner.running():
            QMessageBox.information(self, "TG-hunter", tr("running"))
            return
        if not self.input.toPlainText().strip():
            QMessageBox.warning(self, "TG-hunter", tr("id_need_input"))
            return
        if not self.checked_libraries():
            QMessageBox.warning(self, "TG-hunter", tr("id_need_lib"))
            return
        self.save_settings()
        self._next = "round1"
        self.start(self.fetch_args(write=True), child_env())

    def offer_merge(self, folder, thr, matrix):
        """Overlap matrix (if asked) / merge proposal for pairs reaching the threshold."""
        an = nearest.Analysis.load(folder)
        mats = an.state.get("overlap")
        if not mats:
            return
        pairs = nearest.overlap_pairs(mats, thr)
        if matrix or (pairs and QMessageBox.question(self, "TG-hunter", tr("id_merge_ask", len(pairs), thr)) ==
                      QMessageBox.StandardButton.Yes):
            OverlapDialog(folder, thr, self).exec()

    def after_run(self):
        step, self._next = self._next, None
        if step == "build16s":
            rc, stopped = getattr(self, "_last_rc", 0), getattr(self, "_last_stopped", False)
            self._lib_done.append((self._lib_current, tr("bl_ok") if rc == 0 and not stopped else tr("bl_failed")))
            if stopped:
                self._lib_done += [(j[0], tr("bl_skipped")) for j in self._lib_jobs]
                self._lib_jobs = []
            if self._lib_jobs:                      # a failed library does not stop the others
                QTimer.singleShot(300, self.next_library)
                return
            self.fill_libraries()
            if len(self._lib_done) > 1:
                self.log.feed("\n" + tr("bl_summary", ", ".join("%s: %s" % d for d in self._lib_done)) + "\n")
            return
        new = [d for d in nearest.list_analyses(self.datadir_path()) if os.path.basename(d) not in self._before] \
            if hasattr(self, "_before") else []
        if step == "round1" and new:
            self.select(new[-1])
            self.offer_merge(new[-1], self.thr1.currentData(), self.mat1.isChecked())
            IdentResultDialog(new[-1], self).show()
        elif step and step.startswith("round2:"):
            folder = step.split(":", 1)[1]
            self.select(folder)
            an = nearest.Analysis.load(folder)
            many = [r for r in (an.state.get("round2") or {}).get("results", [])
                    if "new genomes (>" in (r.get("status") or "")]
            redo = []
            for r in many:
                if QMessageBox.question(self, "TG-hunter", tr("id_many_ask", ", ".join(r["members"]), r.get("new"),
                                                              rank_label(r.get("rank") or ""), r.get("taxon"))) == \
                        QMessageBox.StandardButton.Yes:
                    redo.append(r["members"][0])
            if redo:
                self.run_round2(folder, extra=["--yes", "--groups", ",".join(redo)])
                return
            self.ask_addlib(folder)
            IdentResultDialog(folder, self, prefer="round2").show()

    def ask_addlib(self, folder, ask=True):
        an = nearest.Analysis.load(folder)
        st = an.state.get("round2") or {}
        if not (st.get("staging") and os.path.isdir(st["staging"])):
            return
        if ask and QMessageBox.question(self, "TG-hunter", tr("id_addlib_ask", st.get("staged", 0))) != \
                QMessageBox.StandardButton.Yes:
            return
        try:
            _, n, total = nearest.add_to_library(self.datadir_path(), st["staging"], self.blast.text() or None,
                                                 progress=lambda m: self.log.feed(m + "\n"))
            st["staging"] = None
            an.save()
            self.fill_libraries()
            self.reload_results()
            self.log.feed(tr("id_addlib_done", n, total) + "\n")
        except Exception as e:
            QMessageBox.warning(self, "TG-hunter", str(e))

    # ---- results (right side)
    def ident_results_group(self):
        """Results: three sections (title + help on one line); the two lists share the height."""
        g = QGroupBox(tr("id_results_title"))
        v = QVBoxLayout(g)

        def section(key, help_key, stretch):
            box = QGroupBox(tr(key))
            group_header(v, box, help_key)
            v.addWidget(box, stretch)
            return QVBoxLayout(box)
        # analyses (step 1)
        va = section("id_res_local", "h_id_results", 1)
        self.results = QListWidget()
        self.results.setMinimumHeight(60)
        self.results.itemDoubleClicked.connect(lambda *_: self.open_result())
        self.results.currentItemChanged.connect(lambda *_: self.sync_selection())
        va.addWidget(self.results, 1)
        b = QHBoxLayout()
        for key, fn in (("reload", self.reload_results), ("delete_result", self.delete_result),
                        ("id_folder", self.open_folder)):
            x = QPushButton(tr(key))
            x.clicked.connect(fn)
            b.addWidget(x)
        b.addStretch(1)
        for key, fn in (("id_merge", self.open_merge), ("id_open", self.open_result)):
            x = QPushButton(tr(key))
            x.clicked.connect(fn)
            b.addWidget(x)
        va.addLayout(b)
        # round 2
        vb = section("id_res_ncbi", "h_id_res_ncbi", 1)
        self.results2 = QListWidget()
        self.results2.setMinimumHeight(60)
        self.results2.itemDoubleClicked.connect(lambda *_: self.open_result2())
        vb.addWidget(self.results2, 1)
        b = QHBoxLayout()
        b.addStretch(1)
        self.btn_addlib = QPushButton(tr("id_addlib_btn"))
        self.btn_addlib.clicked.connect(self.addlib_selected)
        b.addWidget(self.btn_addlib)
        x = QPushButton(tr("id_open"))
        x.clicked.connect(self.open_result2)
        b.addWidget(x)
        vb.addLayout(b)
        # genomes checked: batch, open, remove genomes now in GTDB, folder
        vc = section("id_res_new", "h_id_new", 0)
        bt = QHBoxLayout()
        self.batches = QComboBox()
        self.batches.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        bt.addWidget(self.batches, 1)
        x = QPushButton(tr("id_open"))
        x.clicked.connect(self.open_genomes)
        bt.addWidget(x)
        vc.addLayout(bt)
        b = QHBoxLayout()
        x = QPushButton(tr("id_dedup"))
        x.clicked.connect(self.dedup_genomes)
        b.addWidget(x)
        b.addStretch(1)
        x = QPushButton(tr("id_folder"))
        x.clicked.connect(lambda: open_url(QUrl.fromLocalFile(
            os.path.join(self.datadir_path(), "databases", "genomes")).toString()))
        b.addWidget(x)
        vc.addLayout(b)
        return g

    def reload_results(self):
        self.results.clear()
        self.results2.clear()
        for d in nearest.list_analyses(self.datadir_path()):
            try:
                st = nearest.Analysis.load(d).state
            except Exception:
                continue
            it = QListWidgetItem(tr("id_item", st["prefix"], st.get("round", 0), len(st.get("units", [])),
                                    st.get("created", "")))
            it.setData(Qt.ItemDataRole.UserRole, d)
            self.results.addItem(it)
            r2 = st.get("round2")
            if r2:
                staged = r2.get("staging") and os.path.isdir(r2["staging"])
                it2 = QListWidgetItem(tr("id_r2_item", st["prefix"], len(r2.get("results", [])), r2.get("staged", 0),
                                         tr("id_r2_staged") if staged else ""))
                it2.setData(Qt.ItemDataRole.UserRole, d)
                self.results2.addItem(it2)
        cur = self.batches.currentData()
        self.batches.clear()
        self.batches.addItem(tr("id_all_batches"), "")
        try:
            for b in nearest.genome_batches(self.datadir_path()):
                self.batches.addItem(tr("id_batch_item", b["analysis"], b["date"], b["genomes"]), b["analysis"])
        except Exception:
            pass
        set_combo(self.batches, cur or "")

    def open_genomes(self):
        if not nearest.read_genome_info(self.datadir_path()):
            QMessageBox.information(self, "TG-hunter", tr("id_no_genomes"))
            return
        dlg = GenomeListDialog(self.datadir_path(), self.batches.currentData() or None, self)
        self.dialogs.append(dlg)
        dlg.show()

    def dedup_genomes(self):
        if self.runner.running():
            QMessageBox.information(self, "TG-hunter", tr("running"))
            return
        try:
            n, removed = nearest.dedup_genomes(self.datadir_path(), self.blast.text() or None,
                                               progress=lambda m: self.log.feed(m + "\n"))
        except Exception as e:
            QMessageBox.warning(self, "TG-hunter", str(e))
            return
        self.fill_libraries()
        self.reload_results()
        QMessageBox.information(self, "TG-hunter", tr("id_dedup_done", n, removed))

    def auto_search(self):
        it = self.results.currentItem()
        d = it.data(Qt.ItemDataRole.UserRole) if it else None
        if not d:
            QMessageBox.information(self, "TG-hunter", tr("id_auto_need"))
            return
        an = nearest.Analysis.load(d)
        if an.state.get("round", 0) < 1:
            QMessageBox.information(self, "TG-hunter", tr("id_auto_need"))
            return
        rel = nearest.related_taxa(an)
        path = nearest.write_related(an, rel)
        for r in rel:
            self.log.feed("%-28s %-7s GTDB: %-22s LPSN: %-18s SeqCode: %-18s %s\n" % (
                ", ".join(r["members"]), r.get("rank") or "-", r.get("gtdb") or "-", r.get("latin") or "-",
                r.get("seqcode") or "-", r.get("note") or ""))
        self.log.feed(path + "\n")
        main = self.window()
        dbs = [n for n, k in (("GTDB", "gtdb"), ("LPSN", "lpsn"), ("SeqCode", "seqcode")) if self.auto[k].isChecked()]
        tabs = {"GTDB": main.gtdb, "LPSN": main.lpsn, "SeqCode": main.seqcode}
        bottoms = {db: t.bottom.currentData() for db, t in tabs.items()
                   if getattr(t, "bottom", None) is not None and t.bottom.currentData() in nearest.LOW_RANKS}
        plan = nearest.push_plan(an, rel, dbs, self.datadir_path(), bottoms)
        use_ncbi = self.auto["ncbi"].isChecked() and self.auto["ncbi"].isEnabled()
        if not use_ncbi:
            plan = [p for p in plan if p["database"] != "NCBI (new genomes)"]
        todo = [p for p in plan if p["status"] in ("search", "refresh")]
        notes = "\n".join("%s: %s" % (", ".join(r["members"]), r["note"]) for r in rel if r.get("note"))
        if not todo and not any(p["status"] in ("reuse", "existing", "listed") for p in plan):
            QMessageBox.information(self, "TG-hunter", tr("id_auto_none") + ("\n\n" + notes if notes else ""))
            return
        lines = []
        for p in plan:
            if p["status"] in ("search", "refresh", "existing", "reuse"):
                lines.append("%s – %s: %s → %s (%s)" % (p["inputs"], p["database"], p["taxon"], p["result"],
                                                        tr("id_push_" + p["status"])))
            elif p["status"] == "listed":
                lines.append("%s – NCBI: %s" % (p["inputs"], p["note"]))
        text = "\n".join(lines) + ("\n\n" + notes if notes else "")
        if QMessageBox.question(self, "TG-hunter", tr("id_auto_confirm", text)) != QMessageBox.StandardButton.Yes:
            return
        rec = nearest.write_push_record(an, plan)
        self.log.feed(tr("id_push_written", rec) + "\n")
        started = []
        for db, tab in tabs.items():
            jobs = [(p["taxon"], None) for p in todo if p["database"] == db]
            if jobs:
                tab.enqueue(jobs)
                started.append("%s (%d)" % (db, len(jobs)))
        QMessageBox.information(self, "TG-hunter", tr("id_auto_started", ", ".join(started) or "-") +
                                "\n" + tr("id_push_written", rec))

    def sync_selection(self):
        it = self.results.currentItem()
        d = it.data(Qt.ItemDataRole.UserRole) if it else None
        try:
            has2 = bool(d and nearest.Analysis.load(d).state.get("round2"))
        except Exception:
            has2 = False
        self.auto["ncbi"].setEnabled(has2)
        if hasattr(self, "auto_for"):
            self.auto_for.setText(tr("id_auto_for", os.path.basename(d)) if d else tr("id_auto_pick"))
            self.auto_for.setStyleSheet("" if d else "color: gray;")
        for i in range(self.results2.count()):
            if self.results2.item(i).data(Qt.ItemDataRole.UserRole) == d:
                self.results2.setCurrentRow(i)

    def select(self, folder):
        self.reload_results()
        for i in range(self.results.count()):
            if self.results.item(i).data(Qt.ItemDataRole.UserRole) == folder:
                self.results.setCurrentRow(i)

    def open_folder(self):
        d = self.current_result()
        if d:
            open_url(QUrl.fromLocalFile(d).toString())

    def open_result(self):
        d = self.current_result()
        if d:
            dlg = IdentResultDialog(d, self)
            self.dialogs.append(dlg)
            dlg.show()

    def current_result2(self):
        it = self.results2.currentItem()
        if not it:
            QMessageBox.information(self, "TG-hunter", tr("no_selection"))
            return None
        return it.data(Qt.ItemDataRole.UserRole)

    def open_result2(self):
        d = self.current_result2()
        if d:
            dlg = IdentResultDialog(d, self, prefer="round2")
            self.dialogs.append(dlg)
            dlg.show()

    def addlib_selected(self):
        d = self.current_result2()
        if d:
            self.ask_addlib(d, ask=False)

    def open_merge(self):
        d = self.current_result()
        if not d:
            return
        if not nearest.Analysis.load(d).state.get("overlap"):
            QMessageBox.information(self, "TG-hunter", tr("id_no_overlap"))
            return
        OverlapDialog(d, self.thr1.currentData(), self).exec()

    def round2(self):
        d = self.current_result()
        if not d:
            return
        if self.runner.running():
            QMessageBox.information(self, "TG-hunter", tr("running"))
            return
        an = nearest.Analysis.load(d)
        if an.state.get("round", 0) < 1:
            QMessageBox.warning(self, "TG-hunter", tr("id_need_round1"))
            return
        # merging can also be done now (if not done after step 1)
        if not an.state.get("groups"):
            self.offer_merge(d, self.thr2.currentData(), self.mat2.isChecked())
            an = nearest.Analysis.load(d)
        elif self.mat2.isChecked():
            OverlapDialog(d, self.thr2.currentData(), self).exec()
            an = nearest.Analysis.load(d)
        extra = []
        for g in nearest.group_units(an):
            if not any(u.get("query") for u in g):
                continue
            ids = [x for x in ((u.get("closest") or {}).get("identity") for u in g) if x is not None]
            if ids and max(ids) < nearest.THRESHOLDS[1][1]:
                from PySide6.QtWidgets import QInputDialog
                items = [tr("id_skip")] + [rank_label(r) for r in nearest.DISTANT_RANKS]
                choice, ok = QInputDialog.getItem(self, "TG-hunter", tr("id_distant_ask", ", ".join(
                    u["id"] for u in g), max(ids)), items, 0, False)
                if ok and choice != items[0]:
                    extra += ["--distant-rank", nearest.DISTANT_RANKS[items.index(choice) - 1]]
                break
        self.save_settings()
        self.run_round2(d, extra)

    def run_round2(self, folder, extra=()):
        args = self.common_args() + ["round2", "-i", folder]
        if self.strict.isChecked():
            args.append("--strict")
        if self.keep.isChecked():
            args.append("--keep-genomes")
        self._next = "round2:" + folder
        self.start(args + list(extra), child_env())


class CheckCombo(QComboBox):
    """Drop-down list with check boxes; stays open while items are ticked."""
    changed = Signal()

    def __init__(self, placeholder=""):
        super().__init__()
        from PySide6.QtGui import QStandardItemModel
        self.setModel(QStandardItemModel(self))
        self.setEditable(True)
        self.lineEdit().setReadOnly(True)
        self.lineEdit().setPlaceholderText(placeholder)
        self.lineEdit().installEventFilter(self)
        self.view().pressed.connect(self._toggle)
        self._keep = False
        self.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
        self.setMinimumContentsLength(24)

    def eventFilter(self, obj, ev):
        from PySide6.QtCore import QEvent
        if obj is self.lineEdit() and ev.type() == QEvent.Type.MouseButtonPress:
            self.showPopup()
            return True
        return False

    def add(self, text, data, checked=False):
        from PySide6.QtGui import QStandardItem
        it = QStandardItem(text)
        it.setData(data, Qt.ItemDataRole.UserRole)
        it.setFlags(Qt.ItemFlag.ItemIsEnabled | Qt.ItemFlag.ItemIsUserCheckable)
        it.setData(Qt.CheckState.Checked if checked else Qt.CheckState.Unchecked, Qt.ItemDataRole.CheckStateRole)
        self.model().appendRow(it)
        self.update_text()

    def clear_items(self):
        self.model().clear()
        self.update_text()

    def _toggle(self, index):
        it = self.model().itemFromIndex(index)
        it.setCheckState(Qt.CheckState.Unchecked if it.checkState() == Qt.CheckState.Checked else Qt.CheckState.Checked)
        self._keep = True
        self.update_text()
        self.changed.emit()

    def hidePopup(self):
        if self._keep:
            self._keep = False
            return
        super().hidePopup()

    def checked(self):
        m = self.model()
        return [m.item(i).data(Qt.ItemDataRole.UserRole) for i in range(m.rowCount())
                if m.item(i).checkState() == Qt.CheckState.Checked]

    def update_text(self):
        m = self.model()
        names = [m.item(i).text() for i in range(m.rowCount()) if m.item(i).checkState() == Qt.CheckState.Checked]
        self.lineEdit().setText(names[0] if len(names) == 1 else tr("co_n_selected", len(names)) if names else "")
        self.lineEdit().setToolTip("\n".join(names))


COMMON_ZH = {"nomenclatural_status": "命名状态", "taxonomic_status": "分类状态", "type_species": "代表模式种",
             "type_strains": "模式菌株", "authors": "作者", "year": "年份", "pub_title": "文章标题", "pub_link": "文章链接",
             "publication": "出处", "type_name": "命名模式", "accession": "基因组登录号", "ncbi_name": "NCBI 名称",
             "strain": "菌株", "type_material": "模式材料", "genome_kind": "基因组类型", "assembly_level": "组装水平",
             "genome_size": "基因组大小（bp）", "gc": "GC（%）", "contigs": "contig 数", "n50": "N50",
             "ssu_count": "16S rRNA 基因数"}
NCBI_ZH = {"release_date": "发布日期", "status": "16S 状态", "16S_length": "16S 长度（bp）", "copies": "16S 拷贝数",
           "assembly_status": "组装状态", "ani_status": "NCBI ANI 检查", "ani_best": "NCBI ANI 最佳匹配",
           "ani_value": "NCBI ANI（%）", "atypical": "非典型基因组", "submitter": "提交者",
           "first_analysis": "首次发现于", "in_gtdb": "现已在 GTDB 中"}


def fit_list(lw, lo=5, hi=10):
    """List box as high as its entries: at least lo, at most hi lines (then it scrolls)."""
    row = lw.sizeHintForRow(0) if lw.count() else lw.fontMetrics().height() + 4
    row = max(row, lw.fontMetrics().height() + 2)
    n = min(max(lw.count(), lo), hi)
    frame = 2 * lw.frameWidth() + 4
    sb = lw.horizontalScrollBar().sizeHint().height() if lw.horizontalScrollBar().isVisible() else 0
    lw.setFixedHeight(n * row + frame + sb)


class CollectTab(BaseTab):
    """3.0: merge the results pushed for identified inputs (and imported tables) into one table; filter it in the
    table window; download genome datasets with NCBI Datasets."""
    module, cli, script = "Collect", "collect", "TGH_Collect.py"

    def __init__(self, settings):
        super().__init__()
        self.init_base(settings)
        self.fuzzy = None
        self.groups = []
        self._job = None
        self.dl_table = ""
        left = QWidget()
        lv = QVBoxLayout(left)
        lv.setContentsMargins(0, 0, 0, 0)
        sub = QLabel(tr("co_subtitle"))
        sub.setWordWrap(True)
        sub.setStyleSheet("color: gray;")
        lv.addWidget(sub)
        dl = QHBoxLayout()
        self.datadir = PathEdit("dir")
        self.datadir.setText(settings.value("collect/datadir", "") or settings.value("ident/datadir", "") or "")
        dl.addWidget(QLabel(tr("datadir")))
        dl.addWidget(self.datadir, 1)
        dl.addWidget(HelpButton("h_datadir"))
        lv.addLayout(dl)
        bold = "QGroupBox { font-weight: 600; } QGroupBox * { font-weight: normal; }"
        # 1. inputs
        g1 = QGroupBox(tr("co_inputs"))
        g1.setStyleSheet(bold)
        g1v = QVBoxLayout(g1)
        h = QHBoxLayout()
        self.combo = CheckCombo(tr("co_inputs_ph"))
        self.combo.changed.connect(self.selection_changed)
        h.addWidget(self.combo, 1)
        b = QPushButton(tr("reload"))
        b.clicked.connect(self.reload_groups)
        h.addWidget(b)
        h.addWidget(HelpButton("h_co_inputs"))
        g1v.addLayout(h)
        ah = QHBoxLayout()
        self.ani_label = QLabel(tr("co_ani_for"))
        ah.addWidget(self.ani_label)
        self.ani_min = QSpinBox()
        self.ani_min.setRange(0, 2000)
        self.ani_min.setSuffix(" bp")
        self.ani_min.setValue(int(settings.value("collect/ani_min", 400)))
        ah.addWidget(self.ani_min)
        self.btn_ani = QPushButton(tr("co_ani_go"))
        self.btn_ani.clicked.connect(self.run_ani)
        ah.addWidget(self.btn_ani)
        ah.addStretch(1)
        ah.addWidget(HelpButton("h_co_ani"))
        g1v.addLayout(ah)
        lv.addWidget(g1)
        # 2. source files
        g2 = QGroupBox(tr("co_files_n"))
        g2.setStyleSheet(bold)
        fv = QVBoxLayout(g2)
        self.files = QListWidget()
        self.files.setMinimumHeight(120)
        self.files.itemChanged.connect(lambda *_: self.file_toggled())
        self.files.itemDoubleClicked.connect(lambda *_: self.show_in_page())
        fv.addWidget(self.files)
        b = QHBoxLayout()
        for key, fn in (("co_import", self.import_files), ("co_remove", self.remove_file),
                        ("co_show", self.show_in_page)):
            x = QPushButton(tr(key))
            x.clicked.connect(fn)
            b.addWidget(x)
        b.addStretch(1)
        b.addWidget(HelpButton("h_co_files"))
        fv.addLayout(b)
        lv.addWidget(g2)
        # 3. merge
        g3 = QGroupBox(tr("co_merge_n"))
        g3.setStyleSheet(bold)
        mv = QVBoxLayout(g3)
        self.dirty_label = QLabel("")
        self.dirty_label.setStyleSheet("color: #c0392b;")
        self.dirty_label.setWordWrap(True)
        mv.addWidget(self.dirty_label)
        self.type_lookup = QCheckBox(tr("co_type_lookup"))
        self.type_lookup.setToolTip(tr("co_type_lookup_tip"))
        self.type_lookup.setChecked(settings.value("collect/type_lookup", "true") == "true")
        self.type_lookup.toggled.connect(lambda on: self.settings.setValue("collect/type_lookup",
                                                                           "true" if on else "false"))
        mv.addWidget(self.type_lookup)
        pr = QHBoxLayout()
        pr.addWidget(QLabel(tr("co_primary")))
        self.primary = QComboBox()
        self.primary.addItem(tr("co_primary_lpsn"), "lpsn")
        self.primary.addItem(tr("co_primary_gtdb"), "gtdb")
        self.primary.setToolTip(tr("co_primary_tip"))
        self.primary.setCurrentIndex(max(0, self.primary.findData(settings.value("collect/primary", "lpsn"))))
        self.primary.currentIndexChanged.connect(
            lambda _i: self.settings.setValue("collect/primary", self.primary.currentData()))
        pr.addWidget(self.primary, 1)
        mv.addLayout(pr)
        m = QHBoxLayout()
        m.addStretch(1)
        self.btn_fetch = QPushButton(tr("co_merge"))
        self.btn_fetch.setMinimumWidth(110)
        self.btn_fetch.clicked.connect(self.fetch)
        self.btn_stop = QPushButton(tr("stop"))
        self.btn_stop.setEnabled(False)
        self.btn_stop.clicked.connect(self.runner.stop)
        m.addWidget(self.btn_fetch)
        m.addWidget(self.btn_stop)
        m.addStretch(1)
        m.addWidget(HelpButton("h_co_merge"))
        mv.addLayout(m)
        lv.addWidget(g3)
        lv.addStretch(1)
        self.finish_layout(left, self.right_group())
        self.datadir.edit.textChanged.connect(lambda *_: (self.reload_groups(), self.reload_results()))
        self.reload_groups()
        self.reload_results()

    # ---- right side
    def right_group(self):
        g = QGroupBox(tr("id_results_title"))
        v = QVBoxLayout(g)
        # merged tables
        box = QGroupBox(tr("co_tables"))
        group_header(v, box, "h_co_tables")
        v.addWidget(box)
        tv = QVBoxLayout(box)
        self.results = QListWidget()
        self.results.itemDoubleClicked.connect(lambda *_: self.open_result())
        tv.addWidget(self.results)
        tv.addLayout(self.buttons([("reload", self.reload_results), ("delete_result", self.delete_result),
                                   ("id_folder", self.open_folder)], ("id_open", self.open_result)))
        # download
        box = QGroupBox(tr("co_download"))
        group_header(v, box, "h_co_download")
        v.addWidget(box)
        dv = QGridLayout(box)
        self.dl_label = QLabel(tr("co_dl_none"))
        self.dl_label.setWordWrap(True)
        dv.addWidget(self.dl_label, 0, 0, 1, 3)
        x = QPushButton(tr("co_dl_table"))
        x.clicked.connect(self.choose_download_table)
        dv.addWidget(x, 0, 3)
        dv.addWidget(QLabel(tr("co_dl_name")), 1, 0)
        self.dl_name = QLineEdit()
        dv.addWidget(self.dl_name, 1, 1, 1, 3)
        self.dl_types = {}
        saved = (self.settings.value("collect/dl_types", "genome") or "genome").split(",")
        for i, t in enumerate(("genome", "protein", "gff", "cds", "gbff")):
            cb = QCheckBox(tr("co_type_" + t))
            cb.setChecked(t in saved)
            self.dl_types[t] = cb
            dv.addWidget(cb, 2 + i // 2, 2 * (i % 2), 1, 2)
        self.btn_dl = QPushButton(tr("co_dl_go"))
        self.btn_dl.clicked.connect(self.download)
        dv.addWidget(self.btn_dl, 5, 3)
        # datasets
        box = QGroupBox(tr("co_datasets"))
        group_header(v, box, "h_co_datasets")
        v.addWidget(box)
        sv = QVBoxLayout(box)
        self.datasets = QListWidget()
        self.datasets.itemDoubleClicked.connect(lambda *_: self.open_dataset())
        sv.addWidget(self.datasets)
        sv.addLayout(self.buttons([("reload", self.reload_datasets), ("delete_result", self.delete_dataset),
                                   ("id_folder", self.open_dataset_folder)], ("id_open", self.open_dataset)))
        v.addStretch(1)
        return g

    def buttons(self, items, last):
        b = QHBoxLayout()
        for key, fn in items:
            x = QPushButton(tr(key))
            x.clicked.connect(fn)
            b.addWidget(x)
        b.addStretch(1)
        x = QPushButton(tr(last[0]))
        x.clicked.connect(last[1])
        b.addWidget(x)
        return b

    def busy_buttons(self):
        return [self.btn_fetch, self.btn_dl, self.btn_ani]

    # ---- settings
    def sel_key(self):
        return "|".join(sorted(self.combo.checked()))

    def _json(self, key):
        try:
            return json.loads(self.settings.value(key, "") or "{}")
        except ValueError:
            return {}

    def save_settings(self):
        s = self.settings
        s.setValue("collect/datadir", self.datadir.text())
        s.setValue("collect/groups", json.dumps(self.combo.checked()))
        s.setValue("collect/dl_types", ",".join(t for t, cb in self.dl_types.items() if cb.isChecked()))
        s.setValue("collect/ani_min", self.ani_min.value())

    def mark_dirty(self, *_):
        self.dirty_label.setText(tr("co_dirty"))

    def showEvent(self, e):
        super().showEvent(e)
        if e is not None and not self.runner.running():      # pushes made on page 1.0 meanwhile
            QTimer.singleShot(0, self.reload_groups)

    # ---- inputs and files
    def reload_groups(self):
        try:
            chosen = set(json.loads(self.settings.value("collect/groups", "") or "[]"))
        except ValueError:
            chosen = set()
        if self.combo.model().rowCount():
            chosen = set(self.combo.checked())
        self.combo.clear_items()
        self.groups = collect.list_groups(self.datadir_path())
        for g in self.groups:
            self.combo.add(g["label"] + ("" if g["pushed"] else tr("co_not_pushed")), g["id"], g["id"] in chosen)
        self.fill_files()

    def selection_changed(self):
        self.fill_files()
        self.mark_dirty()

    def update_ani(self):
        on = bool(self.combo.checked()) and not self.runner.running()
        for w in (self.ani_label, self.ani_min, self.btn_ani):
            w.setEnabled(on)

    def selected_groups(self):
        ids = set(self.combo.checked())
        return [g for g in self.groups if g["id"] in ids]

    def fill_files(self):
        self.files.blockSignals(True)
        self.files.clear()
        key = self.sel_key()
        off = set(self._json("collect/unticked").get(key, []))
        files = collect.group_files(self.datadir_path(), self.selected_groups()) if key else []
        files += [dict(f, kind="table", exists=os.path.exists(f["path"]),
                       label="%s: %s (%s)" % (f["source"], os.path.basename(f["path"]), tr("co_imported")))
                  for f in self._json("collect/imports").get(key, [])]
        for f in files:
            it = QListWidgetItem(f["label"] + ("" if f["exists"] else tr("co_missing")))
            it.setData(Qt.ItemDataRole.UserRole, f)
            it.setToolTip("%s\n%s" % (f["path"] if f.get("kind") != "ncbi" else ", ".join(f["accessions"]),
                                      "\n".join(f.get("inputs", []))))
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            on = f["exists"] and f["path"] not in off
            it.setCheckState(Qt.CheckState.Checked if on else Qt.CheckState.Unchecked)
            if not f["exists"]:
                it.setForeground(QBrush(QColor("#999999")))
            self.files.addItem(it)
        self.files.blockSignals(False)
        fit_list(self.files)
        self.update_ani()

    def file_items(self):
        return [self.files.item(i) for i in range(self.files.count())]

    def file_toggled(self):
        key = self.sel_key()
        d = self._json("collect/unticked")
        d[key] = [it.data(Qt.ItemDataRole.UserRole)["path"] for it in self.file_items()
                  if it.checkState() != Qt.CheckState.Checked]
        self.settings.setValue("collect/unticked", json.dumps(d))
        self.mark_dirty()

    def import_files(self):
        key = self.sel_key()
        if not key:
            QMessageBox.information(self, "TG-hunter", tr("co_need_group"))
            return
        paths, _ = QFileDialog.getOpenFileNames(self, "", "", "Tables (*.tsv *.csv *.xlsx *.txt);;All (*)")
        if not paths:
            return
        d = self._json("collect/imports")
        lst = d.setdefault(key, [])
        for p in paths:
            src = None
            try:
                src = collect.guess_source(p)
            except Exception:
                pass
            if not src:
                from PySide6.QtWidgets import QInputDialog
                src, ok = QInputDialog.getItem(self, "TG-hunter", tr("co_source_q", os.path.basename(p)),
                                               ["GTDB", "LPSN", "SeqCode"], 0, False)
                if not ok:
                    continue
            if not any(f["path"] == p for f in lst):
                lst.append({"path": p, "source": src})
        self.settings.setValue("collect/imports", json.dumps(d))
        self.fill_files()
        self.mark_dirty()

    def remove_file(self):
        it = self.files.currentItem()
        if not it:
            return
        f = it.data(Qt.ItemDataRole.UserRole)
        if f.get("kind") != "table":          # pushed results are only unticked
            it.setCheckState(Qt.CheckState.Unchecked)
            return
        d = self._json("collect/imports")
        key = self.sel_key()
        d[key] = [x for x in d.get(key, []) if x["path"] != f["path"]]
        self.settings.setValue("collect/imports", json.dumps(d))
        self.fill_files()
        self.mark_dirty()

    def show_in_page(self):
        it = self.files.currentItem()
        if not it:
            return
        f = it.data(Qt.ItemDataRole.UserRole)
        main = self.window()
        if f.get("kind") == "ncbi":
            dlg = GenomeListDialog(self.datadir_path(), None, self)
            dlg.show()
            self.dialogs.append(dlg)
            return
        if f.get("kind") == "table":
            QDesktopServices.openUrl(QUrl.fromLocalFile(f["path"]))
            return
        tab = {"GTDB": main.gtdb, "LPSN": main.lpsn, "SeqCode": main.seqcode}[f["source"]]
        main.tabs.setCurrentWidget(tab)
        tab.reload_results()
        folder = os.path.dirname(f["path"])
        for i in range(tab.results.count()):
            if os.path.normpath(tab.results.item(i).data(Qt.ItemDataRole.UserRole)) == os.path.normpath(folder):
                tab.results.setCurrentRow(i)
                break

    # ---- ANI
    def file_args(self):
        args = []
        for g in self.selected_groups():
            args += ["-g", g["id"]]
        for it in self.file_items():
            f = it.data(Qt.ItemDataRole.UserRole)
            on = it.checkState() == Qt.CheckState.Checked
            if f.get("kind") == "table" and on:
                args += ["--add", "%s=%s" % (f["source"], f["path"])]
            elif f.get("kind") != "table" and not on and f["exists"]:
                args += ["--skip", f["path"]]
        return args

    def run_ani(self):
        if self.runner.running():
            QMessageBox.information(self, "TG-hunter", tr("running"))
            return
        groups = self.selected_groups()
        if not groups:
            QMessageBox.warning(self, "TG-hunter", tr("co_need_group"))
            return
        files = [it.data(Qt.ItemDataRole.UserRole) for it in self.file_items()
                 if it.checkState() == Qt.CheckState.Checked]
        if not files:
            QMessageBox.warning(self, "TG-hunter", tr("co_need_file"))
            return
        QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            targets = collect.ani_targets(self.datadir_path(), files, self.ani_min.value(),
                                          progress=lambda *_: None)
        except Exception as e:
            targets = None
            QMessageBox.warning(self, "TG-hunter", str(e))
        finally:
            QApplication.restoreOverrideCursor()
        if targets is None:
            return
        if not targets:
            QMessageBox.information(self, "TG-hunter", tr("co_ani_no_target", self.ani_min.value()))
            return
        dlg = AniSetupDialog(groups, targets, self.ani_min.value(), self)
        if dlg.exec() != QDialog.DialogCode.Accepted:
            return
        args = ["--datadir", self.datadir_path(), "ani"] + self.file_args() + \
            ["--min-16s", str(self.ani_min.value()), "--threads", str(max(1, (os.cpu_count() or 2) - 1))]
        for m, p in dlg.chosen.items():
            args += ["--genome", "%s=%s" % (m, p)]
        blast = self.settings.value("ident/blast", "")
        if blast:
            args += ["--blast-bin", blast]
        self.save_settings()
        self._job = "ani"
        self.start(args, child_env())

    # ---- merge
    def fetch_args(self):
        args = ["--datadir", self.datadir_path(), "merge"] + self.file_args()
        if not self.type_lookup.isChecked():
            args.append("--no-type-lookup")
        args += ["--primary", self.primary.currentData()]
        blast = self.settings.value("ident/blast", "")
        if blast:
            args += ["--blast-bin", blast]
        return args

    def fetch(self):
        if self.runner.running():
            QMessageBox.information(self, "TG-hunter", tr("running"))
            return
        groups = self.selected_groups()
        if not groups:
            QMessageBox.warning(self, "TG-hunter", tr("co_need_group"))
            return
        if not any(it.checkState() == Qt.CheckState.Checked for it in self.file_items()):
            QMessageBox.warning(self, "TG-hunter", tr("co_need_file") + "\n" + tr("co_no_source"))
            return
        self.save_settings()
        self._job = "merge"
        self._out = os.path.join(self.datadir_path(), "results", "Collect", collect.out_name(groups))
        self.start(self.fetch_args(), child_env())

    def start(self, args, env):
        argv = script_cmd(self.cli, self.script) + args
        self._shown = self.command_text(args)
        for b in self.busy_buttons():
            b.setEnabled(False)
        self.btn_stop.setEnabled(True)
        self.timer.start()
        self.runner.start(argv, env, self._shown)

    def on_finished(self, rc, stopped):
        super().on_finished(rc, stopped)
        if rc != 0 or stopped:
            return
        if self._job == "merge":
            self.dirty_label.setText("")
            self.reload_results()
            self.open_table(getattr(self, "_out", None))
        elif self._job == "download":
            self.reload_datasets()
        elif self._job == "ani":
            self.fill_files()
            self.mark_dirty()

    # ---- merged tables
    def reload_results(self):
        self.results.clear()
        base = os.path.join(self.datadir_path(), "results", "Collect")
        if os.path.isdir(base):
            for d in sorted(os.listdir(base), key=lambda x: -os.path.getmtime(os.path.join(base, x))):
                p = os.path.join(base, d, "%s_merged.tsv" % d)
                if not os.path.exists(p):
                    continue
                try:
                    st = json.load(open(os.path.join(base, d, "settings.json"), encoding="utf-8"))
                except Exception:
                    st = {}
                it = QListWidgetItem("%s   (%s)" % (d, st.get("date", "")))
                it.setData(Qt.ItemDataRole.UserRole, os.path.join(base, d))
                it.setToolTip("\n".join(st.get("groups", [])))
                self.results.addItem(it)
        fit_list(self.results)
        self.reload_datasets()

    def open_result(self):
        d = self.current_result()
        if d:
            self.open_table(d)

    def open_folder(self):
        d = self.current_result() or os.path.join(self.datadir_path(), "results", "Collect")
        if os.path.isdir(d):
            QDesktopServices.openUrl(QUrl.fromLocalFile(d))

    def open_table(self, folder):
        if not folder:
            return
        p = os.path.join(folder, "%s_merged.tsv" % os.path.basename(folder))
        if os.path.exists(p):
            dlg = CollectTableDialog(p, self, self.settings)
            dlg.show()
            self.dialogs.append(dlg)

    # ---- download
    def set_download(self, path, n, source):
        self.dl_table = path
        self.dl_label.setText(tr("co_dl_list", n, source))
        self.dl_label.setToolTip(path)
        self.dl_name.setText(re.sub(r"_(merged|view)$", "", os.path.splitext(os.path.basename(path))[0]))

    def choose_download_table(self):
        it = self.results.currentItem()
        start = (it.data(Qt.ItemDataRole.UserRole) if it else None) or \
            os.path.join(self.datadir_path(), "results", "Collect")
        ps, _ = QFileDialog.getOpenFileNames(self, "", start, "Tables (*.tsv *.csv *.xlsx *.txt);;All (*)")
        if not ps:
            return
        accs, seen = [], set()
        try:
            for p in ps:
                for a, name in collect.table_accessions(*collect.read_table(p)):
                    if a not in seen:
                        seen.add(a)
                        accs.append((a, name, os.path.basename(p)))
        except Exception as e:
            QMessageBox.warning(self, "TG-hunter", "%s\n%s" % (p, e))
            return
        if not accs:
            QMessageBox.warning(self, "TG-hunter", tr("co_dl_noacc"))
            return
        if len(ps) == 1:
            self.set_download(ps[0], len(accs), os.path.basename(ps[0]))
            return
        # several tables: one list of their accessions (first table's name + '_combined')
        d = os.path.join(self.datadir_path(), "results", "Collect")
        os.makedirs(d, exist_ok=True)
        p = os.path.join(d, os.path.splitext(os.path.basename(ps[0]))[0] + "_combined.tsv")
        with open(p, "w", encoding="utf-8") as f:
            f.write("Genome accession\tName\tTable\n")
            for a in accs:
                f.write("\t".join(x.replace("\t", " ") for x in a) + "\n")
        self.set_download(p, len(accs), tr("co_dl_tables", len(ps)))

    def download(self):
        if self.runner.running():
            QMessageBox.information(self, "TG-hunter", tr("running"))
            return
        if not self.dl_table:
            d = self.current_result()
            p = os.path.join(d, "%s_merged.tsv" % os.path.basename(d)) if d else ""
            if not p or not os.path.exists(p):
                QMessageBox.information(self, "TG-hunter", tr("co_dl_none"))
                return
            self.set_download(p, len(collect.table_accessions(*collect.read_table(p))), os.path.basename(d))
        types = [t for t, cb in self.dl_types.items() if cb.isChecked()]
        if not types:
            QMessageBox.warning(self, "TG-hunter", tr("co_dl_notype"))
            return
        name = re.sub(r"[^A-Za-z0-9._-]+", "_", self.dl_name.text().strip()).strip("_") or "dataset"
        if os.path.exists(collect.dataset_dir(self.datadir_path(), name)) and QMessageBox.question(
                self, "TG-hunter", tr("co_dl_exists", name)) != QMessageBox.StandardButton.Yes:
            return
        self.save_settings()
        args = ["--datadir", self.datadir_path(), "download", "-t", self.dl_table, "--name", name,
                "--types", ",".join(types)]
        self._job = "download"
        self.start(args, child_env())

    # ---- datasets
    def reload_datasets(self):
        if not hasattr(self, "datasets"):
            return
        self.datasets.clear()
        for d in collect.list_datasets(self.datadir_path()):
            it = QListWidgetItem(tr("co_ds_item", d["name"], d.get("genomes", 0), d.get("done", 0),
                                    d.get("local", 0), d.get("date", "")))
            it.setData(Qt.ItemDataRole.UserRole, d["folder"])
            it.setToolTip(", ".join(tr("co_type_" + t) for t in d.get("types", [])))
            self.datasets.addItem(it)
        fit_list(self.datasets)

    def current_dataset(self):
        it = self.datasets.currentItem()
        return it.data(Qt.ItemDataRole.UserRole) if it else None

    def open_dataset(self):
        d = self.current_dataset()
        if d and os.path.exists(os.path.join(d, "dataset.tsv")):
            dlg = CollectTableDialog(os.path.join(d, "dataset.tsv"), self, self.settings)
            dlg.show()
            self.dialogs.append(dlg)

    def open_dataset_folder(self):
        d = self.current_dataset() or collect.dataset_dir(self.datadir_path())
        if os.path.isdir(d):
            QDesktopServices.openUrl(QUrl.fromLocalFile(d))

    def delete_dataset(self):
        d = self.current_dataset()
        if d and QMessageBox.question(self, "TG-hunter", tr("confirm_delete", d)) == QMessageBox.StandardButton.Yes:
            import shutil
            shutil.rmtree(d, ignore_errors=True)
            self.reload_datasets()


HIGHER = ("domain", "kingdom", "phylum", "class", "order", "family", "genus")
TREE_ZH = {"domain": "域", "phylum": "门", "class": "纲", "order": "目", "family": "科", "genus": "属",
           "species": "种", "subspecies": "亚种", "genome": "基因组"}
CORE_ZH = {"sources": "来源", "status": "状态", "other_names": "其他名称", "type_strains": "模式菌株", "genomes": "基因组数",
           "strain": "菌株", "type_material": "模式材料", "genome_kind": "基因组类型", "completeness": "完整度",
           "contamination": "污染度", "ssu": "16S rRNA 基因", "genome_size": "基因组大小", "gc": "GC",
           "assembly": "组装", "publication": "发表", "links": "链接", "notes": "备注"}


class AniSetupDialog(QDialog):
    """Before 'Calculate ANI': the genomes to compare and the genome of each input (choose a file for inputs
    given as 16S or name, or leave them out)."""

    def __init__(self, groups, targets, min_len, parent=None):
        super().__init__(parent)
        from PySide6.QtWidgets import QTableWidget, QTableWidgetItem, QHeaderView
        self.setWindowTitle(tr("co_ani_go"))
        self.chosen = {}
        lay = QVBoxLayout(self)
        intro = QLabel(tr("co_ani_intro", len(targets), min_len))
        intro.setWordWrap(True)
        lay.addWidget(intro)
        self.rows = []
        for g in groups:
            an = nearest.Analysis.load(g["analysis"])
            units = {u["id"]: u for u in an.state["units"]}
            for m in g["members"]:
                self.rows.append((m, collect.input_genome(an, units.get(m, {}))))
        t = QTableWidget(len(self.rows), 3)
        t.setHorizontalHeaderLabels([tr("co_ani_input"), tr("co_ani_file"), ""])
        t.verticalHeader().setVisible(False)
        t.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        t.horizontalHeader().setSectionResizeMode(1, QHeaderView.ResizeMode.Stretch)
        self.t, self.Item = t, QTableWidgetItem
        for r, (m, p) in enumerate(self.rows):
            t.setItem(r, 0, QTableWidgetItem(m))
            self.show_file(r, p, own=bool(p))
            if not p:
                b = QPushButton(tr("co_ani_choose"))
                b.clicked.connect(lambda _=False, r=r: self.choose(r))
                t.setCellWidget(r, 2, b)
        t.resizeColumnToContents(0)
        lay.addWidget(t, 1)
        more = QLabel(tr("co_ani_targets") + ", ".join("%s (%s)" % (a, n) if n else a for a, n, _ in targets[:12]) +
                      (" …" if len(targets) > 12 else ""))
        more.setWordWrap(True)
        more.setStyleSheet("color: gray;")
        lay.addWidget(more)
        bb = QHBoxLayout()
        bb.addStretch(1)
        self.ok = QPushButton(tr("co_ani_start"))
        self.ok.setDefault(True)
        self.ok.clicked.connect(self.accept)
        bc = QPushButton(tr("cancel"))
        bc.clicked.connect(self.reject)
        bb.addWidget(self.ok)
        bb.addWidget(bc)
        lay.addLayout(bb)
        self.update_ok()
        self.resize(760, min(520, 220 + 30 * len(self.rows)))

    def show_file(self, r, p, own=False):
        it = self.Item(p if p else tr("co_ani_need"))
        if not p:
            it.setForeground(QBrush(QColor("#b06000")))
        it.setToolTip(p or "")
        self.t.setItem(r, 1, it)

    def choose(self, r):
        m = self.rows[r][0]
        p, _ = QFileDialog.getOpenFileName(self, tr("co_ani_genome", m), "",
                                           "FASTA (*.fna *.fa *.fasta *.fas *.fna.gz *.fa.gz *.fasta.gz *.gz);;All (*)")
        if p:
            self.chosen[m] = p
            self.show_file(r, p)
        self.update_ok()

    def update_ok(self):
        n = sum(1 for m, p in self.rows if p or m in self.chosen)
        self.ok.setEnabled(n > 0)
        self.ok.setText(tr("co_ani_start") + " (%d)" % n)


class CollectTableDialog(QDialog):
    """A merged table arranged by classification (No. + rank columns). Filters: ranks, new-genome 16S identity,
    genomes without 16S, ANI, species without genome, text; column options (Others per source; info of higher
    ranks). Editable; Save writes everything back; Save as / Export / Download genomes use what is shown."""

    def __init__(self, path, tab=None, settings=None):
        super().__init__(tab)
        from PySide6.QtWidgets import QTableWidget, QTableWidgetItem
        self.path, self.tab, self.settings = path, tab, settings
        self.setWindowTitle(os.path.basename(path))
        self.setWindowFlags(Qt.WindowType.Window | Qt.WindowType.WindowMinMaxButtonsHint |
                            Qt.WindowType.WindowCloseButtonHint)
        header, rows = collect.read_table(path)
        rows = [r + [""] * (len(header) - len(r)) for r in rows]
        base = path[:-len("_merged.tsv")] if path.endswith("_merged.tsv") else None

        def load(suffix, default):
            try:
                return json.load(open(base + suffix, encoding="utf-8")) if base else default
            except Exception:
                return default
        conf = load("_conflicts.json", [])
        cmeta = load("_columns.json", [])
        rmeta = load("_rows.json", [])
        self.tree = len(rmeta) == len(rows) and len(cmeta) == len(header)
        if not self.tree:
            cmeta = [{"id": "fixed:" + h, "group": "fixed", "level": "fixed"} for h in header]
            rmeta = [{} for _ in rows]
        self.header, self.cmeta, self.rmeta = header, cmeta, rmeta
        st = (lambda k, d: settings.value("collect/view2_" + k, d)) if settings else (lambda k, d: d)
        v = QVBoxLayout(self)
        fbox = QGroupBox(tr("co_view"))
        fl = QVBoxLayout(fbox)
        # ---- row filters
        r1 = QHBoxLayout()
        ranks = [r for r in collect.TREE_RANKS if any(m.get("rank") == r for m in rmeta)]
        self.rank_top = rank_combo(None, ranks or ["genome"])
        self.rank_bottom = rank_combo(None, ranks or ["genome"])
        known = [r for r in ranks if any(m.get("rank") == r and m.get("known") for m in rmeta)]
        set_combo(self.rank_top, (known or ranks or [""])[0])      # highest rank with information
        set_combo(self.rank_bottom, (ranks or [""])[-1])
        r1.addWidget(QLabel(tr("co_rank_from")))
        r1.addWidget(self.rank_top)
        r1.addWidget(QLabel(tr("co_rank_to")))
        r1.addWidget(self.rank_bottom)
        r1.addSpacing(16)
        gen = [m for m in rmeta if m.get("genome")]
        self.id_on = QCheckBox(tr("co_identity"))
        self.identity = QDoubleSpinBox()
        self.identity.setRange(0, 100)
        self.identity.setDecimals(2)
        self.identity.setSuffix(" %")
        self.identity.setValue(float(st("identity", collect.NEW_GENOME_IDENTITY)))
        has_new = any(m.get("new") and m.get("ident") is not None for m in gen)
        r1.addWidget(self.id_on)
        r1.addWidget(self.identity)
        r1.addSpacing(16)
        self.ani_on = QCheckBox(tr("co_ani_filter"))
        self.ani_thr = QDoubleSpinBox()
        self.ani_thr.setRange(0, 100)
        self.ani_thr.setDecimals(2)
        self.ani_thr.setSuffix(" %")
        self.ani_thr.setValue(float(st("ani", 95.0)))
        has_ani = any(m.get("ani") is not None for m in gen)
        r1.addWidget(self.ani_on)
        r1.addWidget(self.ani_thr)
        r1.addStretch(1)
        r1.addWidget(HelpButton("h_co_view"))
        fl.addLayout(r1)
        r2 = QHBoxLayout()
        self.no16s = QCheckBox(tr("co_no16s"))
        self.no16s.setChecked(True)
        has_no16 = any(m.get("no16s") for m in gen)
        r2.addWidget(self.no16s)
        r2.addSpacing(16)
        # type strains by source (older merged tables: from the Sources column)
        isrc = header.index("Sources") if "Sources" in header else None
        for k, m in enumerate(rmeta):
            if "ts_lpsn" not in m:
                src = rows[k][isrc] if isrc is not None and k < len(rows) and isrc < len(rows[k]) else ""
                m["ts_lpsn"] = "LPSN (type strain" in src
                m["ts_sc"] = "SeqCode (type" in src
        for k, m in enumerate(rmeta):            # older merged tables: LPSN status group of the type strain
            if "ts_lpsn_cat" not in m:
                src = rows[k][isrc] if isrc is not None and k < len(rows) and isrc < len(rows[k]) else ""
                m["ts_lpsn_cat"] = (["other"] if "synonym" in src else ["correct"]) if m.get("ts_lpsn") else []
        ist = header.index("Status") if "Status" in header else None
        for k, m in enumerate(rmeta):            # older merged tables: LPSN status of a taxon row from Status
            if m.get("rank") in ("species", "subspecies") and "lpsn_cat" not in m:
                stv = (rows[k][ist] if ist is not None and k < len(rows) and ist < len(rows[k]) else "").lower()
                src = rows[k][isrc] if isrc is not None and k < len(rows) and isrc < len(rows[k]) else ""
                m["sc"] = "SeqCode" in src
                m["lpsn_cat"] = "" if "LPSN" not in src else "not_valid" if stv.startswith("not validly") or \
                    stv.startswith("not pro-validly") else "correct" if stv.startswith("validly published") and \
                    "; correct name" in stv else "other"
        r2.addWidget(QLabel(tr("co_lpsn_ts")))
        self.ts_lpsn_cb = {}
        for cat in ("correct", "not_valid", "other"):
            cb = QCheckBox(tr("co_lpsn_ts_" + cat))
            cb.setEnabled(any(cat in (m.get("ts_lpsn_cat") or []) or m.get("lpsn_cat") == cat for m in rmeta))
            self.ts_lpsn_cb[cat] = cb
            r2.addWidget(cb)
        r2.addSpacing(10)
        self.ts_sc = QCheckBox(tr("co_only_ts_sc"))
        self.rep_on = QCheckBox(tr("co_only_rep"))
        has_sc = any(m.get("ts_sc") for m in rmeta)
        has_rep = any(m.get("rep") for m in rmeta)
        r2.addWidget(self.ts_sc)
        r2.addWidget(self.rep_on)
        r2.addSpacing(16)
        self.one_strain = QCheckBox(tr("co_one_strain"))
        self.one_strain.setToolTip(tr("co_one_strain_tip"))
        self.one_strain.setChecked(True)
        self.empty_sp = QCheckBox(tr("co_empty_species"))
        self.empty_sp.setChecked(True)
        has_empty = any(m.get("rank") == "species" and not m.get("children") and not m.get("genome")
                        for m in rmeta)
        # first row (before its stretch and help button): the two options that hide rows
        r1.insertSpacing(r1.count() - 2, 16)
        r1.insertWidget(r1.count() - 2, self.one_strain)
        r1.insertWidget(r1.count() - 2, self.empty_sp)
        r2.addStretch(1)
        self.info = QLabel()
        r2.addWidget(self.info)
        fl.addLayout(r2)
        for ok, ws in ((has_new, (self.id_on, self.identity)), (has_ani, (self.ani_on, self.ani_thr)),
                       (has_no16, (self.no16s,)), (has_empty, (self.empty_sp,)),
                       (has_sc, (self.ts_sc,)), (has_rep, (self.rep_on,)),
                       (self.tree, (self.rank_top, self.rank_bottom))):
            for w in ws:
                w.setEnabled(ok)
        # ---- column options
        self.options = {}
        if "Sources" in header:                   # the Sources column can be hidden too
            self.options["core:sources"] = [header.index("Sources")]
        for i, m in enumerate(cmeta):
            if m.get("option"):
                self.options.setdefault(m["option"], []).append(i)
        filled = {i for i in range(len(header)) if any(x[i].strip() for x in rows)}
        r3 = QHBoxLayout()
        self.boxes, self.defaults = {}, {}
        r3.addWidget(QLabel(tr("co_columns_l")))
        cols_w = QWidget()
        cg = QGridLayout(cols_w)
        cg.setContentsMargins(0, 0, 0, 0)
        on = set((st("on", "") or "").split(",")) - {""}
        off = set((st("off", "") or "").split(",")) - {""}
        k = 0
        for opt, idx in self.options.items():
            m = cmeta[idx[0]]
            grp, key = opt.split(":", 1)
            label = (tr("co_others_of", collect.SOURCE_HEADERS.get(grp, grp)) if key == "others" else
                     (CORE_ZH.get(key, header[idx[0]]) if LANG else header[idx[0]]))
            cb = QCheckBox(label)
            self.defaults[opt] = m.get("default", True)
            cb.setChecked(opt in on or (self.defaults[opt] and opt not in off))
            if not any(i in filled for i in idx):
                cb.setChecked(False)
                cb.setVisible(False)
                cb.setEnabled(False)
            else:
                cg.addWidget(cb, k // 9, k % 9)
                k += 1
            cb.toggled.connect(self.apply_filter)
            self.boxes[opt] = cb
        self.higher = QCheckBox(tr("co_higher_info"))
        self.higher.setChecked(False)
        self.higher.toggled.connect(self.apply_filter)
        self.higher.setEnabled(self.tree and any(m.get("rank") in HIGHER for m in rmeta))
        cg.addWidget(self.higher, k // 9, k % 9)
        r3.addWidget(cols_w, 1)
        cv = QVBoxLayout()
        for key, fn in (("co_cols_default", self.cols_default), ("co_cols_all", lambda: self.cols_set(True))):
            x = QPushButton(tr(key))
            x.clicked.connect(fn)
            cv.addWidget(x)
        r3.addLayout(cv)
        fl.addLayout(r3)
        v.addWidget(fbox)
        # ---- table
        t = self.table = QTableWidget(len(rows), len(header))
        t.setHorizontalHeaderLabels(header)
        t.verticalHeader().setVisible(False)
        shade = QBrush(QColor("#eef3f8"))
        for r, row in enumerate(rows):
            notes = conf[r] if r < len(conf) else {}
            m = rmeta[r]
            bold = m.get("type")
            for c, val in enumerate(row):
                it = QTableWidgetItem(val)
                it.setData(Qt.ItemDataRole.UserRole + 1, val)
                if str(c) in notes:
                    it.setBackground(QBrush(QColor("#fff3b0")))
                    it.setToolTip(tr("co_conflict") + "\n" + "\n".join("%s: %s" % kv for kv in notes[str(c)].items()))
                elif m.get("rank") and m.get("rank") != "genome":
                    it.setBackground(shade)
                if bold:
                    f = it.font()
                    f.setBold(True)
                    it.setFont(f)
                t.setItem(r, c, it)
        t.itemChanged.connect(lambda it: it.setData(Qt.ItemDataRole.UserRole + 1, it.text())
                              if not it.data(Qt.ItemDataRole.UserRole + 2) else None)
        t.resizeColumnsToContents()
        for c in range(t.columnCount()):
            t.setColumnWidth(c, min(t.columnWidth(c), 240))
        v.addWidget(t, 1)
        b = QHBoxLayout()
        a, x = table_buttons(self, t, lambda: self.path)
        b.addWidget(a)
        b.addWidget(x)
        if tab is not None and hasattr(tab, "set_download"):
            d = QPushButton(tr("co_to_download"))
            d.clicked.connect(self.to_download)
            b.addWidget(d)
        b.addStretch(1)
        close = QPushButton(tr("close"))
        close.clicked.connect(self.close)
        b.addWidget(close)
        v.addLayout(b)
        for w in (self.rank_top, self.rank_bottom):
            w.currentIndexChanged.connect(self.ranks_changed)
        for w in (self.id_on, self.ani_on, self.no16s, self.empty_sp, self.ts_sc, self.rep_on, self.one_strain,
                  *self.ts_lpsn_cb.values()):
            w.toggled.connect(self.apply_filter)
        for w in (self.identity, self.ani_thr):
            w.valueChanged.connect(self.apply_filter)
        self.apply_filter()
        fit_to_screen(self, 1300, 780)

    # ---- columns
    def cols_default(self):
        for opt, cb in self.boxes.items():
            if cb.isEnabled():
                cb.setChecked(self.defaults.get(opt, True))

    def cols_set(self, on):
        for cb in self.boxes.values():
            if cb.isEnabled():
                cb.setChecked(on)

    def ranks_changed(self, *_):
        from lib.common import rank_index
        bottom = self.rank_bottom.currentData() or "genome"
        if self.higher.isEnabled() and rank_index(bottom) < rank_index("species"):
            self.higher.setChecked(True)
        self.apply_filter()

    # ---- rows
    def row_visibility(self):
        """Visible rows: genome rows by the filters, taxon rows if in the rank range and something below them is
        shown (or they are the lowest rank shown, or a species without genome when allowed)."""
        from lib.common import rank_index
        t = self.table
        lo = rank_index(self.rank_top.currentData() or "domain")
        hi = rank_index(self.rank_bottom.currentData() or "genome")
        flt = ""                                  # (no text filter: rows are chosen with the filters above)
        n = t.rowCount()
        codes = [m.get("code", str(i)) for i, m in enumerate(self.rmeta)]
        txt_match = [True] * n
        if flt:
            for r in range(n):
                txt_match[r] = any(flt in (t.item(r, c).data(Qt.ItemDataRole.UserRole + 1) or "").lower()
                                   for c in range(t.columnCount()) if t.item(r, c) and not t.isColumnHidden(c))
        # a row matches the text if it or one of its higher taxa matches
        match_code = {codes[r] for r in range(n) if txt_match[r]}

        def text_ok(r):
            c = codes[r]
            while True:
                if c in match_code:
                    return True
                if "." not in c:
                    return False
                c = c.rsplit(".", 1)[0]
        vis = [False] * n
        child_vis = {}

        def genome_ok(m):
            """Row filters of a genome, combined as a union: each ticked filter that concerns the genome says
            keep / hide; the genome is shown if any of them keeps it (none concerns it: shown)."""
            on = lambda w: w.isEnabled() and w.isChecked()
            votes = []
            cats = [c for c, w in self.ts_lpsn_cb.items() if on(w)]
            if cats or on(self.ts_sc) or on(self.rep_on):        # 'only these genomes': concerns every genome
                votes.append(any(c in (m.get("ts_lpsn_cat") or []) for c in cats) or
                             (on(self.ts_sc) and bool(m.get("ts_sc"))) or (on(self.rep_on) and bool(m.get("rep"))))
            if on(self.ani_on) and m.get("ani") is not None:    # genomes with an ANI value
                votes.append(m["ani"] >= self.ani_thr.value())
            if on(self.id_on) and m.get("new") and not m.get("no16s"):   # new NCBI genomes with 16S
                votes.append(m.get("ident") is not None and m["ident"] >= self.identity.value())
            if self.no16s.isEnabled() and not self.no16s.isChecked() and m.get("no16s") and m.get("ani") is None:
                votes.append(False)                              # genomes without 16S (and without ANI)
            return any(votes) if votes else True
        def name_ok(m):
            """Species without genome: the LPSN status filters (and SeqCode) judge the row's own name."""
            on = lambda w: w.isEnabled() and w.isChecked()
            cats = [c for c, w in self.ts_lpsn_cb.items() if on(w)]
            if not cats and not on(self.ts_sc):
                return True
            return (m.get("lpsn_cat") in cats) or (on(self.ts_sc) and bool(m.get("sc")))
        for r in range(n - 1, -1, -1):            # children come after their parent
            m = self.rmeta[r]
            rank = m.get("rank", "")
            try:
                if not self.tree:
                    keep = not flt or txt_match[r]
                elif rank == "genome":
                    keep = lo <= rank_index("genome") <= hi and text_ok(r) and genome_ok(m)
                elif rank == "unclassified":
                    keep = child_vis.get(codes[r], False)
                else:
                    ri = rank_index(rank)
                    below = child_vis.get(codes[r], False)
                    if not (lo <= ri <= hi):
                        keep = False
                    elif below:
                        keep = True
                    elif m.get("genome"):           # species row with its type-strain / representative genome
                        keep = text_ok(r) and genome_ok(m)
                    elif ri == hi:
                        keep = text_ok(r)
                    elif not m.get("children"):     # nothing below it in the table
                        keep = text_ok(r) and (rank not in ("species", "subspecies") or
                                               ((not self.empty_sp.isEnabled() or self.empty_sp.isChecked())
                                                and name_ok(m)))
                    else:
                        keep = False
            except Exception as e:                  # never leave the view half-filtered
                keep = True
                self.info.setToolTip("row %d: %s" % (r + 1, e))
            vis[r] = keep
            if keep or child_vis.get(codes[r]):
                parent = codes[r].rsplit(".", 1)[0] if "." in codes[r] else None
                if parent is not None:
                    child_vis[parent] = True
        return vis

    def apply_filter(self, *_):
        from lib.common import rank_index
        t = self.table
        for opt, idx in self.options.items():
            show = self.boxes[opt].isChecked()
            for c in idx:
                t.setColumnHidden(c, not show)
        if self.tree:                            # rank columns outside the range are not shown
            lo = rank_index(self.rank_top.currentData() or "domain")
            hi = rank_index(self.rank_bottom.currentData() or "genome")
            first = True
            for c, h in enumerate(self.header):
                rk = h.lower()
                if rk in collect.TREE_RANKS:
                    hide = not (lo <= rank_index(rk) <= hi)
                    if rk == "genome" and any(m.get("genome") for m in self.rmeta):
                        hide = False if hi >= rank_index("species") else hide
                    t.setColumnHidden(c, hide)
                    if not hide and first:
                        first = False
                        t.blockSignals(True)
                        for r, m in enumerate(self.rmeta):     # 'Unclassified' in the first rank column shown
                            if m.get("rank") == "unclassified" and "." not in m.get("code", "."):
                                for cc, hh in enumerate(self.header):
                                    if hh.lower() in collect.TREE_RANKS and t.item(r, cc):
                                        t.item(r, cc).setText(collect.UNCLASSIFIED if cc == c else "")
                        t.blockSignals(False)
        hide_higher = not self.higher.isChecked()
        t.blockSignals(True)
        for r in range(t.rowCount()):
            blank = self.tree and hide_higher and self.rmeta[r].get("rank") in HIGHER
            for c, m in enumerate(self.cmeta):
                if m.get("level") == "fixed" and m["id"] != "fixed:Sources":
                    continue
                it = t.item(r, c)
                if it is None:
                    continue
                if blank and it.text():
                    it.setData(Qt.ItemDataRole.UserRole + 2, True)
                    it.setText("")
                elif not blank and it.data(Qt.ItemDataRole.UserRole + 2):
                    it.setData(Qt.ItemDataRole.UserRole + 2, False)
                    it.setText(it.data(Qt.ItemDataRole.UserRole + 1) or "")
        t.blockSignals(False)
        vis = self.row_visibility()
        if self.tree and self.one_strain.isChecked():
            vis = self.one_per_strain(vis)
        for r, keep in enumerate(vis):
            t.setRowHidden(r, not keep)
        self.renumber(vis)
        n_g = sum(1 for r, keep in enumerate(vis) if keep and self.rmeta[r].get("genome"))
        self.info.setText(tr("co_rows_info2", sum(vis), n_g))
        if self.settings is not None:
            s = self.settings
            s.setValue("collect/view2_identity", self.identity.value())
            s.setValue("collect/view2_ani", self.ani_thr.value())
            s.setValue("collect/view2_off", ",".join(o for o, cb in self.boxes.items()
                                                     if cb.isEnabled() and not cb.isChecked()))
            s.setValue("collect/view2_on", ",".join(o for o, cb in self.boxes.items()
                                                    if cb.isEnabled() and cb.isChecked()))

    def one_per_strain(self, vis):
        """Genomes of the same strain in one species: only the first one shown is kept (the table lists the type
        strain / representative first). Same strain = same type strain (of the name, or of one synonym), or a
        shared strain designation."""
        isrc = self.header.index("Sources") if "Sources" in self.header else None
        ist = self.header.index("Strain") if "Strain" in self.header else None
        t = self.table
        seen = {}
        vis = list(vis)
        for r, keep in enumerate(vis):
            m = self.rmeta[r]
            if not keep or not m.get("genome"):
                continue
            code = m.get("code", "")
            sp = code if m.get("rank") in ("species", "subspecies") else code.rsplit(".", 1)[0]
            raw = lambda c: (t.item(r, c).data(Qt.ItemDataRole.UserRole + 1) or "") if c is not None and \
                t.item(r, c) else ""
            keys = set()
            tk = m.get("ts_key")
            if tk is None:                       # older merged tables: from the Sources column
                src = raw(isrc)
                tk = ("synonym " + src.split("synonym ", 1)[1]) if "type strain of synonym" in src else \
                    ("name" if "(type strain)" in src or "(type genome)" in src else "")
            if tk and tk != "type material":
                keys.add("T:" + tk)
            keys |= {"S:" + x for _, x in collect.strain_keys(raw(ist))}
            have = seen.setdefault(sp, set())
            if keys & have:
                vis[r] = False
                continue
            have |= keys
        return vis

    def renumber(self, vis):
        """No. of the rows shown: 1, 1.1, 1.1.1 … counted over what is shown (a row hangs from its nearest
        shown higher taxon). The file keeps its own numbers."""
        if "No." not in self.header:
            return
        c = self.header.index("No.")
        t = self.table
        new = {}                                 # original code -> shown code
        count = {}                               # shown parent code ('' = top) -> children so far
        t.blockSignals(True)
        for r, keep in enumerate(vis):
            code = self.rmeta[r].get("code", "") if self.tree else ""
            if not keep:
                continue
            parent = ""
            p = code
            while "." in p:
                p = p.rsplit(".", 1)[0]
                if p in new:
                    parent = new[p]
                    break
            count[parent] = count.get(parent, 0) + 1
            shown = (parent + "." if parent else "") + str(count[parent])
            if code:
                new[code] = shown
            it = t.item(r, c)
            if it is not None:
                it.setText(shown)
        t.blockSignals(False)

    # ---- output
    def visible_rows(self):
        t = self.table
        cols = [c for c in range(t.columnCount()) if not t.isColumnHidden(c)]
        head = [("Genome accession" if self.header[c] == "Genome" else self.header[c]) for c in cols]
        rows = [head + ["Merged No."] if self.tree else head]
        for r in range(t.rowCount()):
            if not t.isRowHidden(r):
                row = [t.item(r, c).text() if t.item(r, c) else "" for c in cols]
                if self.tree:                    # No. of the merged file (16S list, rows.json)
                    row.append(self.rmeta[r].get("code", ""))
                rows.append(row)
        return rows

    def to_download(self):
        rows = self.visible_rows()
        n = len(collect.table_accessions(rows[0], rows[1:]))
        if not n:
            QMessageBox.warning(self, "TG-hunter", tr("co_dl_noacc"))
            return
        base = self.path[:-len("_merged.tsv")] if self.path.endswith("_merged.tsv") else \
            os.path.splitext(self.path)[0]
        p = base + "_view.tsv"
        with open(p, "w", encoding="utf-8") as f:
            for r in rows:
                f.write("\t".join(x.replace("\t", " ") for x in r) + "\n")
        self.tab.set_download(p, n, tr("co_dl_view", os.path.basename(base)))
        QMessageBox.information(self, "TG-hunter", tr("co_dl_ready", n, p))

    def save(self):
        """Write all rows and columns back (filters, hidden columns are views)."""
        t = self.table
        with open(self.path, "w", encoding="utf-8") as f:
            f.write("\t".join(self.header) + "\n")
            for r in range(t.rowCount()):
                f.write("\t".join((t.item(r, c).data(Qt.ItemDataRole.UserRole + 1) or "").replace("\t", " ")
                                  if t.item(r, c) else "" for c in range(t.columnCount())) + "\n")


class SourceList(QWidget):
    """One input box: either files (tables, lists, page results: one path per line, added with the buttons) or
    pasted Latin names / genome or 16S accessions – one kind of input at a time."""

    def __init__(self, tab, key, paste=True):
        super().__init__()
        self.tab, self.key = tab, key
        v = QVBoxLayout(self)
        v.setContentsMargins(0, 0, 0, 0)
        self.box = QPlainTextEdit()
        self.box.setPlaceholderText(tr("tb_input_ph"))
        self.box.setLineWrapMode(QPlainTextEdit.LineWrapMode.NoWrap)
        self.box.setFixedHeight(self.box.fontMetrics().height() * 5 + 14)
        v.addWidget(self.box)
        h = QHBoxLayout()
        for k, fn in (("tb_add_files", self.add_files), ("tb_add_results", self.add_results),
                      ("tb_clear", self.box.clear)):
            b = QPushButton(tr(k))
            b.clicked.connect(fn)
            h.addWidget(b)
        h.addStretch(1)
        self.kind = QLabel("")
        self.kind.setStyleSheet("color: gray;")
        h.addWidget(self.kind)
        v.addLayout(h)
        self.box.textChanged.connect(self.show_kind)
        s = tab.settings
        self.box.setPlainText(s.value("tools/%s_input" % key, "") or "")

    def lines(self):
        return [x.strip() for x in self.box.toPlainText().splitlines() if x.strip()]

    @staticmethod
    def is_path(x):
        return os.path.isabs(os.path.expanduser(x)) and os.path.exists(os.path.expanduser(x))

    def kind_of(self):
        """'files', 'text', 'mixed' or ''."""
        ls = self.lines()
        if not ls:
            return ""
        n = sum(1 for x in ls if self.is_path(x))
        return "files" if n == len(ls) else "text" if n == 0 else "mixed"

    def show_kind(self):
        k = self.kind_of()
        n = len(self.lines())
        self.kind.setText({"files": tr("tb_kind_files", n), "text": tr("tb_kind_text", n),
                           "mixed": tr("tb_kind_mixed")}.get(k, ""))
        self.kind.setStyleSheet("color: #c0392b;" if k == "mixed" else "color: gray;")

    def add_paths(self, ps):
        if not ps:
            return
        if self.kind_of() == "text":
            if QMessageBox.question(self, "TG-hunter", tr("tb_replace_text")) != QMessageBox.StandardButton.Yes:
                return
            self.box.clear()
        have = self.lines()
        new = [p for p in ps if p not in have]
        if new:
            self.box.setPlainText("\n".join(have + new))

    def paths(self):
        return [os.path.expanduser(x) for x in self.lines()] if self.kind_of() == "files" else []

    def text(self):
        return "\n".join(self.lines()) if self.kind_of() == "text" else ""

    def add_files(self):
        ps, _ = QFileDialog.getOpenFileNames(self, tr("tb_add_files"), self.tab.settings.value("tools/lastdir", ""),
                                             "Tables / lists (*.tsv *.csv *.xlsx *.txt *.json);;All (*)")
        self.add_paths(ps)
        if ps:
            self.tab.settings.setValue("tools/lastdir", os.path.dirname(ps[0]))

    def add_results(self):
        dlg = ResultPicker(self.tab.datadir_path(), self)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            self.add_paths(dlg.chosen())

    def save(self):
        self.tab.settings.setValue("tools/%s_input" % self.key, self.box.toPlainText()[:100000])


class ResultPicker(QDialog):
    """Results of the pages (several at once): 2.x result folders, 3.0 merged tables and download views, 1.0
    result tables."""

    def __init__(self, datadir, parent=None):
        super().__init__(parent)
        self.setWindowTitle(tr("tb_add_results"))
        lay = QVBoxLayout(self)
        self.lw = QListWidget()
        res = os.path.join(datadir, "results")
        items = []
        for page in ("LPSN", "SeqCode", "GTDB"):
            d = os.path.join(res, page)
            for f in sorted(os.listdir(d)) if os.path.isdir(d) else []:
                if os.path.exists(os.path.join(d, f, "lpsn_records.json")):
                    items.append(("%s: %s" % (page, f), os.path.join(d, f)))
        d = os.path.join(res, "Collect")
        for root, _, files in sorted(os.walk(d)) if os.path.isdir(d) else []:
            for f in sorted(files):
                if f.endswith(("_merged.tsv", "_view.tsv", "_combined.tsv")):
                    items.append(("3.0: %s" % f, os.path.join(root, f)))
        d = os.path.join(res, "Identification")
        for root, _, files in sorted(os.walk(d)) if os.path.isdir(d) else []:
            for f in sorted(files):
                if f.endswith(("round2_results.csv", "related_taxa.tsv")):
                    items.append(("1.0: %s" % f, os.path.join(root, f)))
        for label, p in items:
            it = QListWidgetItem(label)
            it.setToolTip(p)
            it.setData(Qt.ItemDataRole.UserRole, p)
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            it.setCheckState(Qt.CheckState.Unchecked)
            self.lw.addItem(it)
        if not items:
            lay.addWidget(QLabel(tr("tb_no_results")))
        lay.addWidget(self.lw, 1)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        bb.accepted.connect(self.accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        self.resize(620, 460)

    def chosen(self):
        return [self.lw.item(i).data(Qt.ItemDataRole.UserRole) for i in range(self.lw.count())
                if self.lw.item(i).checkState() == Qt.CheckState.Checked]


class NamePicker(QWidget):
    """Parts of output names: species, strain, accession, or 'Other…' = template of column headers."""

    def __init__(self, tab, key, default=("species", "strain", "accession")):
        super().__init__()
        self.tab, self.key = tab, key
        h = QHBoxLayout(self)
        h.setContentsMargins(0, 0, 0, 0)
        h.addWidget(QLabel(tr("tb_names")))
        self.boxes = {}
        on = (tab.settings.value("tools/%s_names" % key, ",".join(default)) or "").split(",")
        for k in ("species", "strain", "accession"):
            cb = QCheckBox(tr("tb_" + k))
            cb.setChecked(k in on)
            cb.toggled.connect(lambda *_: self.boxes_changed())
            self.boxes[k] = cb
            h.addWidget(cb)
        self.other = QPushButton(tr("tb_other"))
        self.other.clicked.connect(self.ask)
        h.addWidget(self.other)
        self.template = tab.settings.value("tools/%s_template" % key, "") or ""
        self.label = QLabel("")
        self.label.setStyleSheet("color: #2a5d9f;")
        h.addWidget(self.label, 1)
        self.show_template()

    def boxes_changed(self):
        if any(cb.isChecked() for cb in self.boxes.values()):
            self.template = ""
            self.show_template()

    def ask(self):
        from PySide6.QtWidgets import QInputDialog
        t, ok = QInputDialog.getText(self, tr("tb_other"), tr("tb_template_ask"), text=self.template)
        if ok:
            self.template = t.strip()
            for cb in self.boxes.values():
                cb.blockSignals(True)
                cb.setChecked(not self.template and cb.isChecked())
                cb.blockSignals(False)
            self.show_template()

    def show_template(self):
        self.label.setText(self.template)

    def args(self):
        if self.template:
            return ["--template", self.template]
        ks = [k for k, cb in self.boxes.items() if cb.isChecked()] or ["accession"]
        return ["--name", ",".join(ks)]

    def save(self):
        s = self.tab.settings
        s.setValue("tools/%s_names" % self.key, ",".join(k for k, cb in self.boxes.items() if cb.isChecked()))
        s.setValue("tools/%s_template" % self.key, self.template)


class ToolboxTab(BaseTab):
    """Toolbox: genome extraction, 16S extraction, ANI, name replacement (independent areas, two columns)."""
    module, cli, script = "Tools", "tools", "TGH_Tools.py"

    def __init__(self, settings):
        super().__init__()
        self.init_base(settings)
        self.fuzzy = None
        self._shown = ""
        s = settings
        bold = "QGroupBox { font-weight: 600; } QGroupBox * { font-weight: normal; }"

        def area(title, help_key):
            g = QGroupBox()
            g.setStyleSheet(bold)
            v = QVBoxLayout(g)
            h = QHBoxLayout()
            lab = QLabel(title)
            lab.setStyleSheet("font-weight: 600; font-size: 13px;")
            h.addWidget(lab)
            h.addWidget(HelpButton(help_key))
            h.addStretch(1)
            v.addLayout(h)
            return g, v

        self.stops = []

        def run_row(v, key, fn, extra=None):
            """Run button (and an optional button before it) with its own Stop button, centred."""
            h = QHBoxLayout()
            h.addStretch(1)
            if extra is not None:
                h.addWidget(extra)
            b = QPushButton(tr(key))
            b.setMinimumWidth(130)
            b.clicked.connect(fn)
            h.addWidget(b)
            st = QPushButton(tr("stop"))
            st.setEnabled(False)
            st.clicked.connect(self.runner.stop)
            self.stops.append(st)
            h.addWidget(st)
            h.addStretch(1)
            v.addLayout(h)
            return b

        # ---------------- left column: genome extraction, 16S extraction
        left = QWidget()
        lv = QVBoxLayout(left)
        lv.setContentsMargins(0, 0, 0, 0)
        top = QHBoxLayout()
        self.datadir = PathEdit("dir")
        self.datadir.setText(s.value("tools/datadir", "") or s.value("collect/datadir", "") or
                             s.value("ident/datadir", "") or "")
        top.addWidget(QLabel(tr("datadir")))
        top.addWidget(self.datadir, 1)
        top.addWidget(HelpButton("h_datadir"))
        lv.addLayout(top)

        g, v = area(tr("tb_genomes"), "h_tb_genomes")
        self.g_src = SourceList(self, "g")
        v.addWidget(self.g_src)
        self.g_names = NamePicker(self, "g")
        v.addWidget(self.g_names)
        h = QHBoxLayout()
        tg = QGridLayout()
        tg.addWidget(QLabel(tr("tb_types")), 0, 0)
        self.g_types = {}
        on = (s.value("tools/g_types", "genome") or "genome").split(",")
        for i, t in enumerate(("genome", "protein", "gff", "cds", "gbff")):
            cb = QCheckBox(tr("co_type_" + t))
            cb.setChecked(t in on)
            self.g_types[t] = cb
            tg.addWidget(cb, i // 3, 1 + i % 3)
        tg.setColumnStretch(4, 1)
        v.addLayout(tg)
        self.g_lpsn = QCheckBox(tr("tb_lpsn_short"))
        self.g_lpsn.setToolTip(tr("tb_lpsn"))
        self.g_lpsn.setChecked(s.value("tools/g_lpsn", "true") == "true")
        v.addWidget(self.g_lpsn)
        h = QHBoxLayout()
        h.addWidget(QLabel(tr("tb_out_folder")))
        self.g_out = PathEdit("dir")
        self.g_out.setText(s.value("tools/g_out", "") or "")
        h.addWidget(self.g_out, 1)
        v.addLayout(h)
        self.btn_g = run_row(v, "tb_run_genomes", self.run_genomes)
        lv.addWidget(g)

        g, v = area(tr("tb_16s"), "h_tb_16s")
        self.s_src = SourceList(self, "s")
        v.addWidget(self.s_src)
        self.s_names = NamePicker(self, "s", ("species", "strain"))
        v.addWidget(self.s_names)
        og = QGridLayout()
        self.s_all = QCheckBox(tr("tb_all_copies"))
        self.s_sep = QCheckBox(tr("tb_separate"))
        self.s_lpsn = QCheckBox(tr("tb_lpsn_short"))
        self.s_lpsn.setToolTip(tr("tb_lpsn"))
        self.s_gen = QCheckBox(tr("tb_from_genomes"))
        for i, (cb, k, d) in enumerate(((self.s_all, "s_all", "false"), (self.s_sep, "s_sep", "false"),
                                        (self.s_lpsn, "s_lpsn", "true"), (self.s_gen, "s_gen", "true"))):
            cb.setChecked(s.value("tools/" + k, d) == "true")
            og.addWidget(cb, i // 2, i % 2)
        og.setColumnStretch(2, 1)
        v.addLayout(og)
        h = QHBoxLayout()
        h.addWidget(QLabel(tr("tb_out_fasta")))
        self.s_out = PathEdit("save", "FASTA (*.fasta *.fa *.fna)")
        self.s_out.setText(s.value("tools/s_out", "") or "")
        h.addWidget(self.s_out, 1)
        v.addLayout(h)
        self.btn_s = run_row(v, "tb_run_16s", self.run_16s)
        lv.addWidget(g)
        lv.addStretch(1)

        # ---------------- right column: ANI, name replacement
        right = QWidget()
        rv = QVBoxLayout(right)
        rv.setContentsMargins(0, 0, 0, 0)

        g, v = area(tr("tb_ani"), "h_tb_ani")
        self.a_list = QListWidget()
        self.a_list.setSelectionMode(QAbstractItemView.SelectionMode.ExtendedSelection)
        v.addWidget(self.a_list)
        h = QHBoxLayout()
        for k, fn in (("tb_add_genomes", self.ani_add_files), ("tb_add_folder", self.ani_add_folder),
                      ("tb_remove", self.ani_remove)):
            b = QPushButton(tr(k))
            b.clicked.connect(fn)
            h.addWidget(b)
        h.addStretch(1)
        v.addLayout(h)
        self.a_acc = QLineEdit()
        self.a_acc.setPlaceholderText(tr("tb_acc_ph"))
        self.a_acc.setText(s.value("tools/a_acc", "") or "")
        v.addWidget(self.a_acc)
        for p in json.loads(s.value("tools/a_files", "[]") or "[]"):
            self.ani_add(p)
        fit_list(self.a_list, 3, 6)
        h = QHBoxLayout()
        self.a_matrix = QRadioButton(tr("tb_matrix"))
        self.a_one = QRadioButton(tr("tb_one_many"))
        grp = QButtonGroup(self)
        grp.addButton(self.a_matrix)
        grp.addButton(self.a_one)
        (self.a_one if s.value("tools/a_mode", "matrix") == "one" else self.a_matrix).setChecked(True)
        self.a_pick = QPushButton(tr("tb_choose_one"))
        self.a_pick.clicked.connect(self.ani_choose)
        self.a_one.toggled.connect(lambda on: self.a_pick.setEnabled(on))
        self.a_pick.setEnabled(self.a_one.isChecked())
        self.a_chosen = [x for x in (s.value("tools/a_one", "") or "").split("\n") if x]
        self.a_chosen_label = QLabel("")
        self.a_chosen_label.setStyleSheet("color: #2a5d9f;")
        h.addWidget(self.a_matrix)
        h.addWidget(self.a_one)
        h.addWidget(self.a_pick)
        h.addWidget(self.a_chosen_label, 1)
        v.addLayout(h)
        self.show_chosen()
        h = QHBoxLayout()
        self.a_xlsx = QCheckBox(tr("tb_xlsx"))
        self.a_xlsx.setChecked(s.value("tools/a_xlsx", "true") == "true")
        h.addWidget(self.a_xlsx)
        h.addWidget(QLabel(tr("tb_prefix")))
        self.a_prefix = QLineEdit(s.value("tools/a_prefix", "ANI") or "ANI")
        self.a_prefix.setMaximumWidth(120)
        h.addWidget(self.a_prefix)
        h.addStretch(1)
        v.addLayout(h)
        h = QHBoxLayout()
        h.addWidget(QLabel(tr("tb_out_folder")))
        self.a_out = PathEdit("dir")
        self.a_out.setText(s.value("tools/a_out", "") or "")
        h.addWidget(self.a_out, 1)
        v.addLayout(h)
        self.btn_a = run_row(v, "tb_run_ani", self.run_ani)
        rv.addWidget(g)

        g, v = area(tr("tb_rename"), "h_tb_rename")
        h = QHBoxLayout()
        h.addWidget(QLabel(tr("tb_name_table")))
        self.r_table = PathEdit("file", "Tables (*.tsv *.csv *.xlsx *.txt);;All (*)")
        self.r_table.setText(s.value("tools/r_table", "") or "")
        h.addWidget(self.r_table, 1)
        v.addLayout(h)
        f = QGridLayout()
        self.r_from = QLineEdit(s.value("tools/r_from", "Genome accession") or "")
        self.r_to = QLineEdit(s.value("tools/r_to", "Species-Strain") or "")
        for row, (lab, ed) in enumerate(((tr("tb_from"), self.r_from), (tr("tb_to"), self.r_to))):
            f.addWidget(QLabel(lab), row, 0)
            f.addWidget(ed, row, 1)
            b = QToolButton()
            b.setText(tr("tb_headers"))
            b.clicked.connect(lambda _=False, ed=ed, b=b: self.header_menu(ed, b))
            f.addWidget(b, row, 2)
        v.addLayout(f)
        h = QHBoxLayout()
        h.addWidget(QLabel(tr("tb_rename_file")))
        self.r_file = PathEdit("file", "All (*)")
        self.r_file.setText(s.value("tools/r_file", "") or "")
        h.addWidget(self.r_file, 1)
        v.addLayout(h)
        h = QHBoxLayout()
        h.addWidget(QLabel(tr("tb_format")))
        self.r_format = QComboBox()
        from lib import toolbox as _tb
        for k, label, ext in _tb.RENAME_FORMATS:
            self.r_format.addItem(label + ("  (%s)" % ext if ext else ""), k)
        set_combo(self.r_format, s.value("tools/r_format", "auto"))
        h.addWidget(self.r_format, 1)
        self.r_fuzzy = QCheckBox(tr("tb_fuzzy"))
        self.r_fuzzy.setChecked(s.value("tools/r_fuzzy", "true") == "true")
        h.addWidget(self.r_fuzzy)
        v.addLayout(h)
        h = QHBoxLayout()
        h.addWidget(QLabel(tr("tb_out_folder_opt")))
        self.r_out = PathEdit("dir")
        self.r_out.setText(s.value("tools/r_out", "") or "")
        h.addWidget(self.r_out, 1)
        v.addLayout(h)
        self.btn_r0 = QPushButton(tr("tb_preview"))
        self.btn_r0.clicked.connect(lambda: self.run_rename(True))
        self.btn_r = run_row(v, "tb_run_rename", lambda: self.run_rename(False), extra=self.btn_r0)
        rv.addWidget(g)
        rv.addStretch(1)
        self.btn_stop = self.stops[0]
        self.finish_layout(left, right)
        self._hs.setStretchFactor(0, 1)
        self._hs.setStretchFactor(1, 1)

    # ---- layout: two equal columns
    def natural_size(self):
        w, h = super().natural_size()
        return w, max(h, self._g2.sizeHint().height() + 4)

    def fit_panels(self):
        tw = sum(self._hs.sizes()) or self._hs.width()
        self._hs.setSizes([tw // 2, tw - tw // 2])
        _, h = self.natural_size()
        th = sum(self._vs.sizes()) or self._vs.height()
        top = max(200, min(h, th - 80))
        self._vs.setSizes([top, th - top])

    def busy_buttons(self):
        return [self.btn_g, self.btn_s, self.btn_a, self.btn_r, self.btn_r0]

    def reload_results(self):
        pass

    def preview(self):
        return self._shown

    def command_text(self, args):
        return "python3 %s " % self.script + " ".join(quote(a) for a in args)

    def start(self, args):
        if self.runner.running():
            QMessageBox.information(self, "TG-hunter", tr("running"))
            return
        self.save_settings()
        argv = script_cmd(self.cli, self.script) + ["--datadir", self.datadir_path()] + args
        self._shown = self.command_text(["--datadir", self.datadir_path()] + args)
        for b in self.busy_buttons():
            b.setEnabled(False)
        for b in self.stops:
            b.setEnabled(True)
        self.timer.start()
        self.runner.start(argv, child_env(), self._shown)

    def on_finished(self, rc, stopped):
        super().on_finished(rc, stopped)
        for b in self.stops:
            b.setEnabled(False)

    # ---- genome / 16S extraction
    def need_input(self, src):
        k = src.kind_of()
        if k == "mixed":
            QMessageBox.warning(self, "TG-hunter", tr("tb_mixed"))
            return True
        if not k:
            QMessageBox.warning(self, "TG-hunter", tr("tb_need_input"))
            return True
        return False

    def src_args(self, src):
        a = []
        if src.paths():
            a += ["-t"] + src.paths()
        names = [x.strip() for x in src.text().splitlines() if x.strip()]
        if names:
            a += ["-n"] + names
        return a

    def run_genomes(self):
        if self.need_input(self.g_src):
            return
        out = self.g_out.text().strip()
        if not out:
            QMessageBox.warning(self, "TG-hunter", tr("tb_need_out"))
            return
        types = [t for t, cb in self.g_types.items() if cb.isChecked()] or ["genome"]
        args = ["genomes"] + self.src_args(self.g_src) + ["-o", out] + self.g_names.args() + \
            ["--types", ",".join(types)] + ([] if self.g_lpsn.isChecked() else ["--no-lpsn"])
        self.start(args)

    def run_16s(self):
        if self.need_input(self.s_src):
            return
        out = self.s_out.text().strip()
        if not out:
            QMessageBox.warning(self, "TG-hunter", tr("tb_need_out"))
            return
        if os.path.isdir(out):
            out = os.path.join(out, "16S.fasta")
        args = ["16s"] + self.src_args(self.s_src) + ["-o", out] + self.s_names.args()
        args += [x for cb, x in ((self.s_all, "--all-copies"), (self.s_sep, "--separate")) if cb.isChecked()]
        args += [x for cb, x in ((self.s_lpsn, "--no-lpsn"), (self.s_gen, "--no-genomes")) if not cb.isChecked()]
        blast = self.settings.value("ident/blast", "")
        if blast:
            args += ["--blast-bin", blast]
        self.start(args)

    # ---- ANI
    def ani_add(self, p):
        have = [self.a_list.item(i).data(Qt.ItemDataRole.UserRole) for i in range(self.a_list.count())]
        if p and p not in have:
            it = QListWidgetItem(("📁 " if os.path.isdir(p) else "") + os.path.basename(p.rstrip("/")))
            it.setToolTip(p)
            it.setData(Qt.ItemDataRole.UserRole, p)
            self.a_list.addItem(it)
        fit_list(self.a_list, 3, 6)

    def ani_paths(self):
        return [self.a_list.item(i).data(Qt.ItemDataRole.UserRole) for i in range(self.a_list.count())]

    def ani_add_files(self):
        ps, _ = QFileDialog.getOpenFileNames(self, tr("tb_add_genomes"), self.settings.value("tools/gdir", ""),
                                             "FASTA (*.fna *.fa *.fasta *.fas *.fsa *.gz);;All (*)")
        for p in ps:
            self.ani_add(p)
        if ps:
            self.settings.setValue("tools/gdir", os.path.dirname(ps[0]))

    def ani_add_folder(self):
        d = QFileDialog.getExistingDirectory(self, tr("tb_add_folder"), self.settings.value("tools/gdir", ""))
        if d:
            self.ani_add(d)
            self.settings.setValue("tools/gdir", d)

    def ani_remove(self):
        for it in self.a_list.selectedItems():
            self.a_list.takeItem(self.a_list.row(it))
        fit_list(self.a_list, 3, 6)

    def ani_accessions(self):
        return [x for x in re.split(r"[\s,;]+", self.a_acc.text()) if x]

    def ani_names(self):
        from lib import toolbox as _tb
        gs = _tb.gather_genomes(self.ani_paths(), progress=lambda *_: None)
        return [g["name"] for g in gs] + self.ani_accessions()

    def ani_choose(self):
        names = self.ani_names()
        if not names:
            QMessageBox.information(self, "TG-hunter", tr("tb_need_genomes"))
            return
        dlg = QDialog(self)
        dlg.setWindowTitle(tr("tb_choose_one"))
        lay = QVBoxLayout(dlg)
        lab = QLabel(tr("tb_one_intro"))
        lab.setWordWrap(True)
        lay.addWidget(lab)
        flt = QLineEdit()
        flt.setPlaceholderText(tr("filter"))
        lay.addWidget(flt)
        lw = QListWidget()
        for n in names:
            it = QListWidgetItem(n)
            it.setFlags(it.flags() | Qt.ItemFlag.ItemIsUserCheckable)
            it.setCheckState(Qt.CheckState.Checked if n in self.a_chosen else Qt.CheckState.Unchecked)
            lw.addItem(it)
        flt.textChanged.connect(lambda t: [lw.item(i).setHidden(t.lower() not in lw.item(i).text().lower())
                                           for i in range(lw.count())])
        lay.addWidget(lw, 1)
        h = QHBoxLayout()
        for key, state in (("tb_all", Qt.CheckState.Checked), ("tb_none", Qt.CheckState.Unchecked)):
            b = QPushButton(tr(key))
            b.clicked.connect(lambda _=False, st=state: [lw.item(i).setCheckState(st) for i in range(lw.count())
                                                         if not lw.item(i).isHidden()])
            h.addWidget(b)
        h.addStretch(1)
        lay.addLayout(h)
        bb = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        bb.accepted.connect(dlg.accept)
        bb.rejected.connect(dlg.reject)
        lay.addWidget(bb)
        dlg.resize(480, 520)
        if dlg.exec() == QDialog.DialogCode.Accepted:
            self.a_chosen = [lw.item(i).text() for i in range(lw.count())
                             if lw.item(i).checkState() == Qt.CheckState.Checked]
            self.show_chosen()

    def show_chosen(self):
        n = len(self.a_chosen)
        self.a_chosen_label.setText(tr("tb_chosen", n) if n else "")
        self.a_chosen_label.setToolTip("\n".join(self.a_chosen))

    def run_ani(self):
        paths, accs = self.ani_paths(), self.ani_accessions()
        if not paths and not accs:
            QMessageBox.warning(self, "TG-hunter", tr("tb_need_genomes"))
            return
        out = self.a_out.text().strip()
        if not out:
            QMessageBox.warning(self, "TG-hunter", tr("tb_need_out"))
            return
        args = ["ani"]
        if paths:
            args += ["-i"] + paths
        if accs:
            args += ["-a"] + accs
        if self.a_one.isChecked():
            names = set(self.ani_names())
            one = [x for x in self.a_chosen if x in names]
            if not one:
                QMessageBox.warning(self, "TG-hunter", tr("tb_need_one"))
                return
            for x in one:
                args += ["--one", x]
        args += ["-o", out, "--prefix", self.a_prefix.text().strip() or "ANI",
                 "--threads", str(max(1, (os.cpu_count() or 2) - 1))]
        if self.a_xlsx.isChecked():
            args += ["--format", "xlsx"]
        blast = self.settings.value("ident/blast", "")
        if blast:
            args += ["--blast-bin", blast]
        self.start(args)

    # ---- name replacement
    def header_menu(self, edit, button):
        p = self.r_table.text().strip()
        if not p or not os.path.exists(p):
            QMessageBox.information(self, "TG-hunter", tr("tb_need_table"))
            return
        try:
            header, _ = collect.read_table(p)
        except Exception as e:
            QMessageBox.warning(self, "TG-hunter", str(e))
            return
        m = QMenu(self)
        for hname in header:
            m.addAction(hname, lambda h=hname: edit.setText((edit.text().strip() + "-" if edit.text().strip()
                                                             else "") + h))
        m.addSeparator()
        m.addAction(tr("tb_clear"), edit.clear)
        m.exec(button.mapToGlobal(button.rect().bottomLeft()))

    def run_rename(self, dry):
        t = self.r_table.text().strip()
        if not t or not os.path.exists(t):
            QMessageBox.warning(self, "TG-hunter", tr("tb_need_table"))
            return
        f = self.r_file.text().strip()
        if not f or not os.path.isfile(f):
            QMessageBox.warning(self, "TG-hunter", tr("tb_need_files"))
            return
        if not self.r_from.text().strip() or not self.r_to.text().strip():
            QMessageBox.warning(self, "TG-hunter", tr("tb_need_from_to"))
            return
        args = ["rename", "-t", t, "--from", self.r_from.text().strip(), "--to", self.r_to.text().strip(),
                "-f", f, "--format", self.r_format.currentData()]
        if not self.r_fuzzy.isChecked():
            args.append("--exact")
        if self.r_out.text().strip():
            args += ["-o", self.r_out.text().strip()]
        if dry:
            args.append("--dry-run")
        self.start(args)

    def save_settings(self):
        s = self.settings
        s.setValue("tools/datadir", self.datadir.text())
        for w in (self.g_src, self.s_src, self.g_names, self.s_names):
            w.save()
        s.setValue("tools/g_types", ",".join(t for t, cb in self.g_types.items() if cb.isChecked()))
        for k, cb in (("g_lpsn", self.g_lpsn), ("s_all", self.s_all), ("s_sep", self.s_sep), ("s_lpsn", self.s_lpsn),
                      ("s_gen", self.s_gen), ("a_xlsx", self.a_xlsx), ("r_fuzzy", self.r_fuzzy)):
            s.setValue("tools/" + k, "true" if cb.isChecked() else "false")
        for k, w in (("g_out", self.g_out), ("s_out", self.s_out), ("a_out", self.a_out), ("r_table", self.r_table),
                     ("r_out", self.r_out)):
            s.setValue("tools/" + k, w.text())
        s.setValue("tools/a_files", json.dumps(self.ani_paths()))
        s.setValue("tools/a_acc", self.a_acc.text())
        s.setValue("tools/a_mode", "one" if self.a_one.isChecked() else "matrix")
        s.setValue("tools/a_one", "\n".join(self.a_chosen))
        s.setValue("tools/a_prefix", self.a_prefix.text())
        s.setValue("tools/r_from", self.r_from.text())
        s.setValue("tools/r_to", self.r_to.text())
        s.setValue("tools/r_file", self.r_file.text())
        s.setValue("tools/r_format", self.r_format.currentData())


class Placeholder(QWidget):
    def __init__(self):
        super().__init__()
        lay = QVBoxLayout(self)
        lab = QLabel(tr("coming"))
        lab.setAlignment(Qt.AlignmentFlag.AlignCenter)
        lay.addWidget(lab)


class Main(QMainWindow):
    def __init__(self, settings):
        super().__init__()
        self.settings = settings
        self.setWindowTitle(tr("title", VERSION))
        tabs = QTabWidget()
        self.lpsn = LpsnTab(settings)
        self.seqcode = SeqCodeTab(settings)
        self.gtdb = GtdbTab(settings)
        self.ident = IdentTab(settings)
        self.collect = CollectTab(settings)
        self.tools = ToolboxTab(settings)
        # 1 identification, 2.x the three classifications, 3 collecting the genomes
        tabs.addTab(self.ident, tr("tab_ident"))
        tabs.addTab(self.lpsn, tr("tab_lpsn"))
        tabs.addTab(self.seqcode, tr("tab_seqcode"))
        tabs.addTab(self.gtdb, tr("tab_gtdb"))
        tabs.addTab(self.collect, tr("tab_merge"))
        tabs.addTab(self.tools, tr("tab_tools"))
        fm = tabs.tabBar().fontMetrics()
        w = max(fm.horizontalAdvance(tabs.tabText(i)) for i in range(tabs.count())) + 36
        tabs.tabBar().setStyleSheet("QTabBar::tab { width: %dpx; }" % w)
        tabs.setCurrentIndex(int(settings.value("window/tab", 0)))
        self.setCentralWidget(tabs)
        mb = self.menuBar()
        lm = mb.addMenu(tr("language"))
        for i, name in enumerate(("English", "中文")):
            lm.addAction(name, lambda i=i: self.set_lang(i))
        self.tabs = tabs
        self.cmd_label = QLabel()
        self.cmd_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.cmd_label.setFont(fixed_font())
        self.cmd_label.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self.statusBar().addWidget(self.cmd_label, 1)
        self.cmd_timer = QTimer(self)
        self.cmd_timer.setInterval(500)
        self.cmd_timer.timeout.connect(self.show_command)
        self.cmd_timer.start()
        sm = mb.addMenu(tr("root_menu"))
        sm.addAction(tr("root_item"), lambda: choose_root(self, self.settings))
        hm = mb.addMenu(tr("help"))
        hm.addAction(tr("about"), lambda: QMessageBox.about(self, "TG-hunter",
                                                              tr("about_text", VERSION, GUI_VERSION) +
                                                              "\n\nBuild %s\n%s" % (BUILD, ROOT)))
        self.setMinimumSize(640, 480)
        geo = settings.value("window/geometry")
        self._fresh = geo is None or not self.restoreGeometry(geo)
        if self._fresh:
            fit_to_screen(self, 1200, 860)
        QTimer.singleShot(0, self.first_layout)

    def first_layout(self):
        """Sizes can only be measured once the window is shown and styled."""
        if self._fresh:
            self.default_size()
            QApplication.processEvents()
        for t in self.module_tabs():
            t.restore_panels()

    def module_tabs(self):
        return (self.lpsn, self.seqcode, self.gtdb, self.ident, self.collect, self.tools)

    def default_size(self):
        """Just large enough for the settings of every page, the result list and a few log lines."""
        w = h = 0
        for t in self.module_tabs():
            tw, th = t.natural_size()
            w, h = max(w, tw), max(h, th)
        extra = self.menuBar().sizeHint().height() + self.statusBar().sizeHint().height() + 70
        fit_to_screen(self, w + BaseTab.TASK2_WIDTH + 40, h + BaseTab.LOG_HEIGHT + extra)

    def show_command(self):
        t = self.tabs.currentWidget()
        txt = t.preview() if isinstance(t, BaseTab) else ""
        if txt != self.cmd_label.text():
            self.cmd_label.setText(txt)
            self.cmd_label.setToolTip(txt)

    def set_lang(self, i):
        self.settings.setValue("language", i)
        QMessageBox.information(self, "TG-hunter", TEXT["lang_restart"][i])

    def closeEvent(self, e):
        self.settings.setValue("window/geometry", self.saveGeometry())
        self.settings.setValue("window/tab", self.tabs.currentIndex())
        for t in self.module_tabs():
            t.save_settings()
            t.save_panels()
            if t.runner.running():
                t.runner.stop()
        super().closeEvent(e)


STYLE = """
QToolButton#helpButton { background: #e8eef6; color: #2a5d9f; border: 1px solid #c5d5e6;
                         border-radius: 9px; font-weight: 700; padding: 0px; }
QToolButton#helpButton:hover { background: #cddcee; border-color: #2a5d9f; }
"""


def find_root(settings):
    """The TG-hunter folder: next to this program (or one level up), else the folder saved in the settings,
    else the user chooses it. The program made with PyInstaller carries the scripts itself; there the folder
    only gives the default data folder."""
    saved = settings.value("root", "")
    if FROZEN:
        if saved and os.path.isdir(saved):
            return saved
        if sys.platform == "darwin" or not os.access(HERE, os.W_OK):
            # an app bundle (or a read-only install folder): data in the user's home folder
            home = os.path.join(os.path.expanduser("~"), "TG-hunter")
            os.makedirs(home, exist_ok=True)
            return home
        return HERE
    for cand in (saved, HERE, os.path.dirname(HERE), os.getcwd()):
        if valid_root(cand):
            return os.path.abspath(cand)
    start = saved or HERE
    while True:
        QMessageBox.information(None, tr("root_title"), tr("root_ask"))
        p = QFileDialog.getExistingDirectory(None, tr("root_title"), start)
        if not p:
            return None
        if valid_root(p):
            return p
        QMessageBox.warning(None, tr("root_title"), tr("root_bad", p))
        start = p


def choose_root(parent, settings):
    if QMessageBox.question(parent, tr("root_title"), tr("root_now", ROOT)) != QMessageBox.StandardButton.Yes:
        return
    p = QFileDialog.getExistingDirectory(parent, tr("root_title"), ROOT)
    if not p:
        return
    if not FROZEN and not valid_root(p):
        QMessageBox.warning(parent, tr("root_title"), tr("root_bad", p))
        return
    settings.setValue("root", p)
    QMessageBox.information(parent, tr("root_title"), tr("root_restart"))


def main():
    global LANG
    app = QApplication(sys.argv)
    app.setApplicationName("TG-hunter")
    icon = os.path.join(getattr(sys, "_MEIPASS", HERE), "lib", "icon.png")
    if os.path.exists(icon):
        app.setWindowIcon(QIcon(icon))
    if IS_WIN:                     # own taskbar entry and icon instead of the Python one
        try:
            import ctypes
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("TG-hunter.TG-hunter")
        except Exception:
            pass
    app.setStyleSheet(STYLE)
    settings = QSettings("TG-hunter", "TG-hunter")
    try:
        LANG = int(settings.value("language", 0))
    except (TypeError, ValueError):
        LANG = 0
    root = find_root(settings)
    if not root:
        sys.exit(1)
    if not FROZEN and root != HERE:
        settings.setValue("root", root)
    load_modules(root)
    w = Main(settings)
    w.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
