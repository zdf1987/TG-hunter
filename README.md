# TG-hunter – Taxonomy-based Genome Hunter

TG-hunter finds, for a new prokaryotic isolate or any taxon, the related taxa with their names, type strains,
16S rRNA genes and genomes, and brings them together in one table from which genomes and sequences can be
downloaded and compared. It combines **LPSN** (names under the ICNP), the **SeqCode Registry**, **GTDB** and
**NCBI**, attaches information to a genome only with evidence (accession or strain number), and shows where the
sources disagree.

English / 中文 interface · Windows, macOS, Linux · every step also available on the command line.

| Page | Purpose |
|---|---|
| 1.0 Identification | identify genomes / 16S rRNA gene sequences against local 16S libraries; find NCBI genomes not yet in GTDB; search the related taxa |
| 2.1 LPSN · 2.2 SeqCode · 2.3 GTDB | collect a taxon (all names, status, type strains, genomes); select and export (TSV / Excel) |
| 3.0 Collect genomes | merge everything into one table arranged by classification; filters; ANI for genomes without 16S; download genomes |
| Toolbox | genome sequence retrieval · 16S rRNA gene sequence retrieval · ANI matrix / one vs. many · name replacement in trees, alignments and tables |

## Download

[![Build TG-hunter](https://github.com/zdf1987/TG-hunter/actions/workflows/build.yml/badge.svg)](https://github.com/zdf1987/TG-hunter/actions/workflows/build.yml)
[![Latest release](https://img.shields.io/github/v/release/zdf1987/TG-hunter)](https://github.com/zdf1987/TG-hunter/releases/latest)

Ready-made programs (Python not needed): **[latest release](https://github.com/zdf1987/TG-hunter/releases/latest)** ·
[all releases](https://github.com/zdf1987/TG-hunter/releases)

| System | File | Start |
|---|---|---|
| Windows 10/11 (64-bit) | `TG-hunter-<version>-Windows-x64.zip` | unpack, start `TG-hunter.exe` (SmartScreen: *More info → Run anyway*) |
| macOS, Apple silicon (M1 and later) | `TG-hunter-<version>-macOS-arm64.zip` | unpack, move `TG-hunter.app` to Applications; first start: right-click → *Open* |
| macOS, Intel | `TG-hunter-<version>-macOS-x64.zip` | as above |
| Linux (64-bit) | `TG-hunter-<version>-Linux-x64.tar.gz` | `tar xzf …`, start `TG-hunter/TG-hunter` |

Each download contains the manuals (English and Chinese) and the licence. The apps are not signed, so Windows and
macOS ask for confirmation the first time.

BLAST+ is needed for the 16S and ANI functions: `conda install -c bioconda blast`, `sudo apt install ncbi-blast+`,
or the [NCBI installer](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/).

## Run from the source code

```bash
git clone https://github.com/zdf1987/TG-hunter.git
cd TG-hunter
pip install -r requirements.txt     # PySide6, openpyxl, keyring (optional)
python3 TGH_GUI.py
```

The command-line scripts need only Python 3.8+:

```bash
python3 TGH_LPSN.py fetch -t Aerococcaceae --bottom species
python3 TGH_Tools.py genomes -n "Abiotrophia, Aerococcus" -o type_genomes --name species,strain
python3 TGH_Tools.py ani -i genomes/ -o ani_out --format xlsx
```

## Manual

- User manual: [English](docs/TG-hunter_Manual_EN.pdf), [中文](docs/TG-hunter_Manual_ZH.pdf)
- Command-line guide (all scripts, options and methods): [English](docs/TG-hunter_CLI_Guide_EN.pdf)

The ready-made programs contain the PDF files too.

## Building the programs

The workflow [`.github/workflows/build.yml`](.github/workflows/build.yml) checks the code on every push and builds
the programs for Windows, macOS (Apple silicon and Intel) and Linux with PyInstaller
([`packaging/TG-hunter.spec`](packaging/TG-hunter.spec)).

- Test build: *Actions → Build TG-hunter → Run workflow*; the programs appear under *Artifacts* of the run.
- Release: `git tag v1.0.0 && git push origin v1.0.0` – the programs and the manuals are published on the
  Releases page.
- Local build: `pip install -r requirements.txt -r requirements-build.txt` then
  `pyinstaller packaging/TG-hunter.spec --noconfirm` (output in `dist/`).

## Data sources

LPSN (CC BY-SA 4.0), SeqCode Registry (CC BY 4.0), GTDB, NCBI, LTPlus. Please cite the sources you use (see the
manual, chapter "Data sources and citation").

## License

TG-hunter is free software: you can redistribute it and/or modify it under the terms of the
**GNU General Public License v3.0** (see [`LICENSE`](LICENSE)). It comes with no warranty.
The ANI module is a Python port of ani.rb from the enveomics collection (Artistic License 2.0).
Data obtained from the sources keep their own licences (see above).

---

## 中文简介

TG-hunter（基于分类的基因组汇集工具）用于为新分离的原核生物菌株或任意类群查找近缘类群，以及它们的名称、模式菌株、
16S rRNA 基因和基因组，并汇总成一张表，可直接下载和比较基因组与序列。程序整合 LPSN、SeqCode 注册库、GTDB 和
NCBI，只在有证据（登录号或菌株号）时才把信息放到基因组上，并标出各数据源不一致之处。

- 打包好的程序（无需 Python）：[最新版本下载](https://github.com/zdf1987/TG-hunter/releases/latest)。Windows 下载 `Windows-x64.zip`；
  Apple 芯片 Mac 下载 `macOS-arm64.zip`，Intel Mac 下载 `macOS-x64.zip`；Linux 下载 `Linux-x64.tar.gz`。解压即可使用；
  首次打开时 Windows 选“更多信息 → 仍要运行”，macOS 右键点击应用选“打开”。
- 从源代码运行：`git clone https://github.com/zdf1987/TG-hunter.git`，`pip install -r requirements.txt`，然后 `python3 TGH_GUI.py`。
- 16S 和 ANI 功能需要 BLAST+。
- 用户手册（中文）：[`docs/TG-hunter_Manual_ZH.pdf`](docs/TG-hunter_Manual_ZH.pdf)；命令行说明（英文）：[`docs/TG-hunter_CLI_Guide_EN.pdf`](docs/TG-hunter_CLI_Guide_EN.pdf)。
- 许可证：GNU 通用公共许可证第 3 版（GPL-3.0），见 `LICENSE`。
