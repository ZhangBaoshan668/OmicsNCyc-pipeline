# OmicsNCyc Windows 版 · 下载与安装

[OmicsNCyc-pipeline](https://github.com/ZhangBaoshan668/OmicsNCyc-pipeline)（氮循环功能基因一站式分析流程）的 **Windows 本地离线安装版**。

一次安装，即可在 Windows 10/11 上离线完成从原始测序数据到丰度表、多样性分析、出版级图表的全流程 —— **无需服务器、无需命令行经验、无需另装 Python / R / BLAST / DIAMOND 等任何软件**。

---

## ⬇️ 下载

安装包体积约 **475 MB**（`OmicsNCyc-Setup-win64.exe`），因超出 GitHub 单文件 100 MB 限制，请从以下镜像下载：

### 百度网盘（国内推荐）

| | |
|---|---|
| **链接** | https://pan.baidu.com/s/1U90Kos7QODr0xkFA9TkrtA?pwd=7z84 |
| **提取码** | `7z84` |

### Zenodo（学术引用 / 长期归档）

> 链接待补充（DOI: `10.5281/zenodo.XXXXXXX`）

---

## 💻 最低配置要求

安装程序会在安装前自动检测，**不满足则弹出提示并中止安装**：

| 项目 | 要求 |
|------|------|
| 操作系统 | Windows 10 / 11（64 位） |
| CPU | ≥ 8 逻辑核心 |
| 内存 | ≥ 16 GB |
| 磁盘可用空间 | ≥ 120 GB（安装盘） |

> 配置阈值可在 `config/min_requirements.json` 中调整。

---

## 🚀 安装与运行

1. 下载 `OmicsNCyc-Setup-win64.exe`，**双击运行**（如遇杀软拦截请加入白名单，内置工具均为官方原版二进制）；
2. 按向导选择安装目录，等待解压完成（全依赖约 3–5 GB）；
3. 双击安装目录下的 **`Run-OmicsNCyc.bat`** 打开分析环境；
4. 准备分析目录：

```
D:\my_analysis\
    raw_data\     单端测序数据（*.fq.gz / *.fastq.gz）
    list.txt      样本重命名列表（原样本号 <TAB> 新样本号）
    gene.txt      基因 <TAB> 参考序列长度
    metadata.txt  表头 SampleID / Group 两列
```

5. 运行一条命令即可：

```bat
cd /d D:\my_analysis
python "<安装目录>\OmicsNCyc-pipeline\nitrogen_rpkm_win.py" -i . -l list.txt -g gene.txt -m metadata.txt -o ./
```

参数与 Linux 版完全一致（`-i/-l/-g/-m/-o` 必填，`-t/-d/-q/-c/-e` 可选，`-t` 默认取本机逻辑核心数）。

### 快速试跑（自带示例数据）

```bat
cd /d <安装目录>\OmicsNCyc-pipeline\Example_data
python ..\nitrogen_rpkm_win.py -i Example_data -l Example_data\list.txt -g Example_data\gene.txt -m Example_data\metadata.txt -o ./ -t 16
```

跑通后结果分别位于 `merge\`、`alpha\`、`beta\`、`network\`、`taxonomy\`。

---

## 📦 内置组件

| 组件 | Windows 方案 |
|------|--------------|
| bash / awk / sed / paste / xargs / jq | Git Portable + jq.exe |
| Python（主控脚本） | python-3.12.10 embeddable |
| fastp（质控） | 官方 Windows 二进制 |
| DIAMOND（功能基因比对） | 官方 Windows 二进制 |
| BLAST+ blastx（分类注释） | NCBI x64-win64 |
| USEARCH / VSEARCH（聚类、OTU 表） | 免费版二进制 + vsearch |
| R 4.4.1 + ggplot2 / vegan / igraph / WGCNA / ggpubr / ggprism 等 | 便携式 R + 离线 R 包库 |
| seqtk | 纯 Python 等价实现 |

数据库（71 个氮循环功能基因的 DIAMOND / BLAST+ 索引）随安装包一同内置。

---

## 📖 分析流程

| 阶段 | 内容 |
|------|------|
| 1/5 | 逐样本 QC（fastp）、DIAMOND 比对、RPKM/CPM 定量、BLAST+ 分类注释 |
| 2/5 | 多样本结果合并，长表转宽表（Kingdom → Species 七个分类层级） |
| 3/5 | USEARCH/VSEARCH 去冗余、OTU 聚类、OTU 表构建 |
| 4/5 | Alpha 多样性（richness / chao1 / ACE / Shannon / Simpson / invSimpson）与 Beta 多样性 |
| 5/5 | 统计分析与出图（堆叠柱状图、Alpha 箱线图含显著性字母标记、PCoA/NMDS、共现网络图等） |

---

## ❓ 常见问题

- **杀毒软件报警**：内置工具均为官方原版二进制，被拦截请加白名单。
- **想用 64 位 USEARCH**：默认内置免费版；如已购授权，将 `usearch64.exe` 重命名为 `usearch.exe` 替换 `OmicsNCyc-pipeline\software\usearch.exe` 即可。
- **日志排查**：每步并行任务日志为工作目录下的 `*.plog` 文件。
- **重跑前**：请删除上次生成的样本子目录与 `merge\` 等，避免新旧结果混杂。

---

## 📄 引用

若本流程对您的研究有帮助，请引用：

> Zhang et al. (2026) OmicsNCyc: a one-stop pipeline for nitrogen-cycling functional gene analysis. *Molecular Ecology Resources*.

代码仓库：https://github.com/ZhangBaoshan668/OmicsNCyc-pipeline
