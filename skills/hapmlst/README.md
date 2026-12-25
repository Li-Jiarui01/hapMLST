# hapmlst skill · readlink-rc2-open-20261223

本目录是冻结版 **hapMLST B62 RC2-open** 配套的智能体技能包，用于单样本 / 批量运行分型与结果审计。

## 与程序版本的对应关系

| 项 | 值 |
|---|---|
| Git 标签 | `readlink-rc2-open-20261223` |
| 原冻结提交 | `2093e753c259ce9497277205e675fe68332975f6` |
| 对应程序入口 | `B62/readlink_call.py`（Python 版） |
| 发布包目录名 | `hapMLST_2093e753`（须含 `VERSION`、`SHA256SUMS`、`B62`） |
| 校验锁定 | `scripts/run_hapmlst.py` 固定 `TAG`、`VERSION` 与 `SHA256SUMS` 的 SHA256（`1c23f4124b96f8b0bee559bdae5d42c367bbb5021c42352073df85e7fed3780b`），执行前逐文件校验 |

- 包装器只调用冻结版 caller，并逐字保留其原始 TSV 与日志；**不修改程序、权重、数据库或已有运行结果**。
- 旧 2026-04 Perl 版配套 skill 位于分支 `backup/perl-20260416` 的 `skills/hapmlst/`，面向 `build/run/stat/anno/trace` 子命令，与本目录**不可混用**。

## 目录内容

| 文件 | 用途 |
|---|---|
| `SKILL.md` | 技能主文档：输入与方案判定、方案别名、运行环境、调用方式、退出码与结果解读 / 审计规范 |
| `agents/openai.yaml` | OpenAI / Codex 技能注册元数据（`display_name: hapMLST`） |
| `scripts/run_hapmlst.py` | 包装器：逐样本 / 方案调用 `B62/readlink_call.py`，校验发布包，输出 `summary.tsv` 与 `run.json` |
| `README.md` | 本说明：版本对应、安装与路径配置 |

## 安装

将整个 `skills/hapmlst/` 目录复制到智能体的技能目录（例如 WorkBuddy 的 `~/.workbuddy/skills/hapmlst`，或项目主机上的 `$R/skills/hapmlst`），保持 `SKILL.md`、`agents/`、`scripts/` 三层结构不变。

运行环境：Linux + Python 及 NumPy、SciPy、pysam、threadpoolctl（依赖版本以发布包的 `requirements.txt` 为准；本仓库冻结包内另附 `B62/requirements-tested.txt`）。FASTQ 输入另需 BWA 与 SAMtools；BAM 输入需坐标排序且已建索引，并记录与参考 FASTA 一致的来源。始终用同一 Python 解释器运行包装器与 caller，且在存放数据的主机上执行。

## 路径配置

默认面向项目 fat04 主机：

```bash
R=/datapool/bioinfo/lijr/project/20190514_MLST/result2612
export HAPMLST_HOME="$R/17_hapMLST_final_2093e753_20261225/hapMLST_2093e753"
export HAPMLST_DB_ROOT="$R/02_reference_DB/hapMLST_DB"
export SKILL="$R/skills/hapmlst"
```

其他主机可用 `HAPMLST_HOME`、`HAPMLST_DB_ROOT` 环境变量，或向包装器传 `--release`、`--db-root` 覆盖。`HAPMLST_DB_ROOT` 应指向包含各方案目录的父目录；`db/Strain` 下的建库归档与旧 `b62.py` CLI 属于其他用途。

## 快速使用

```bash
RUN="$SKILL/scripts/run_hapmlst.py"
python3 "$RUN" --sample "$ID" --species ecoli --fastq "$R1" "$R2" --out-dir "$NEW_DIR"
python3 "$RUN" --sample "$ID" --species kpn --bam "$BAM" --out-dir "$NEW_DIR"
python3 "$RUN" --manifest "$SHEET" --check
python3 "$RUN" --manifest "$SHEET" --out-dir "$NEW_DIR"
python3 "$RUN" --verify-release
```

批量清单为 UTF-8 TSV，固定五列 `sample  species  bam  r1  r2`，未用字段留空（BAM 行需保留两个尾随制表符）；路径相对清单或为绝对路径。默认 `auto` 模式并使用冻结权重，`--mode fixed` / `--mode linked` 仅用于显式分支对照，不传历史 scope / weighted / training 选项。每次执行使用新的输出目录，不覆盖既往结果。

退出码：`0` 处理完成（含生物学 no-call）、`1` 至少一行失败（查看逐行错误与日志，保留完整分母并在新目录重试修正行）、`2` 环境 / 清单 / 用法错误。结果审计以 `summary.tsv`、`run.json` 及编号 TSV / 日志为准；`ambiguous`、`partial`、`no_coverage`、`no_call` 分别报告，`failed` 属技术错误；`prob` 是未校准的排序分，不等于相对丰度。
