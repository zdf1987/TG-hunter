# PyInstaller spec for TG-hunter (Windows, macOS, Linux).
# Build from the repository root:   pyinstaller packaging/TG-hunter.spec --noconfirm
# Output: dist/TG-hunter/ (Windows, Linux) or dist/TG-hunter.app (macOS).
# The program runs its own command-line scripts:  TG-hunter --cli tools ani ...  ==  python3 TGH_Tools.py ani ...
import os
import sys

from PyInstaller.utils.hooks import collect_submodules

ROOT = os.path.abspath(os.path.join(SPECPATH, ".."))
sys.path.insert(0, ROOT)

SCRIPTS = ["TGH_LPSN", "TGH_SeqCode", "TGH_GTDB", "TGH_NCBI", "TGH_Nearest", "TGH_Build16S", "TGH_Collect",
           "TGH_Tools"]
hidden = SCRIPTS + collect_submodules("lib") + ["openpyxl"]
try:                                   # optional: LPSN password in the system keyring
    import keyring                     # noqa: F401
    hidden += collect_submodules("keyring")
except ImportError:
    pass

# only the Qt parts the program uses (keeps the download small)
excludes = ["PySide6.QtWebEngineCore", "PySide6.QtWebEngineWidgets", "PySide6.QtWebEngineQuick", "PySide6.Qt3DCore",
            "PySide6.QtQuick", "PySide6.QtQml", "PySide6.QtMultimedia", "PySide6.QtPdf", "PySide6.QtCharts",
            "PySide6.QtDataVisualization", "PySide6.QtBluetooth", "PySide6.QtPositioning", "PySide6.QtSql",
            "tkinter", "matplotlib", "numpy", "pandas", "PIL", "lxml", "chardet"]

a = Analysis(
    [os.path.join(ROOT, "TGH_GUI.py")],
    pathex=[ROOT],
    hiddenimports=hidden,
    datas=[(os.path.join(ROOT, "lib", "icon.png"), "lib")],
    excludes=excludes,
    noarchive=False,
)
pyz = PYZ(a.pure)
exe = EXE(
    pyz, a.scripts, [],
    exclude_binaries=True,
    name="TG-hunter",
    console=False,                     # windowed; the --cli runs write to the pipe given by the program
    disable_windowed_traceback=False,
    upx=False,
    icon=os.path.join(ROOT, "packaging", "icon",
                      "TG-hunter.icns" if sys.platform == "darwin" else "TG-hunter.ico"),
)
coll = COLLECT(exe, a.binaries, a.datas, name="TG-hunter", upx=False)

if sys.platform == "darwin":
    app = BUNDLE(
        coll,
        name="TG-hunter.app",
        bundle_identifier="org.tghunter.TG-hunter",
        icon=os.path.join(ROOT, "packaging", "icon", "TG-hunter.icns"),
        info_plist={"CFBundleShortVersionString": os.environ.get("TGH_VERSION", "1.0"),
                    "NSHighResolutionCapable": True},
    )
