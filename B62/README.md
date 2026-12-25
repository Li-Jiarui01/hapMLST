> For RC2 Open use [OPEN_LOSO.md](OPEN_LOSO.md) and readlink_call.py. The B62 guide and its earlier LOSO results below apply to the separate count-based entry point.

# hapMLST B62 跨物种通用版

**B62-open-20261221**　分支 release/B62-open-20261221，基于 B62-coverage-20261221（dc501e721b7bda66eef1cb61cc67da7b25804f87）。原四套参考矩阵和全部推理权重保持不变。版本名以 Git 标签为准。manifest.json 的 version 仅指原始权重。留一验证见 hapMLST_B62_LOSO_Report.md。旧报告仅做历史对照。

## 参考方案与通用权重

每行指定一个已知物种和分型方案。程序对该方案内的 ST 估计相对丰度，不能据此推断物种间的丰度。通用模型是默认选项。

| 清单名称 | 内置方案 | 权重 |
|---|---|---|
| ecoli | Escherichia_coli_achtman，7 基因座 | 通用或专用 |
| kpn | Klebsiella_pneumoniae | 通用或专用 |
| efae | Enterococcus_faecium | 通用或专用 |
| sau | Staphylococcus_aureus | 通用或专用 |
| salmonella / sen | Salmonella_enterica | 通用 |
| mitis / smit | Streptococcus_mitis | 通用 |
| sepid / sep | Staphylococcus_epidermidis | 通用 |
| paer / pae | Pseudomonas_aeruginosa | 通用 |
| kox | Klebsiella_oxytoca | 通用 |
| ecoli8 | Escherichia_coli，8 基因座 | 通用 |

可直接填方案全名。ecoli 与 Escherichia_coli 指向不同的方案，样本前缀必须与参考一致。未给出专用权重的方案在 weighted 模式自动使用 general。requested_mode 记录请求，model 记录实际权重。transfer 为 trained_scheme、unvalidated_scheme 或 not_evaluated。新方案即使 confidence 为 high，仍标记为 unvalidated_scheme。scheme 给出实际方案，reference_id 是原四个内置方案的 NPZ SHA256 或补充方案三份源文件 SHA256 按下列顺序串联后再做 SHA256。

其他方案传 --db-root 或设置 B62_DB_ROOT，程序在该父目录下查找以清单 species 命名的子目录。Python 入口用 b62.configure_root(path)。标识限英数字开头，后续允许英数字、点、连字符和下划线。内置名称优先，其他版本需用独立方案名。子目录应提供三个文件。

- final_matrix.tsv 是以 ST 为首列的 0/1 矩阵，列名为 contig_position_allele。
- all_ST.pos 无表头，前三列与矩阵列名对应，定义计算顺序。矩阵允许额外列。
- gene_directions.tsv 包含表头与四列，依次是 contig、起点、终点和方向。区间两端都包含在内。每个目标坐标需唯一落入一个区间，每个区间至少有一个目标坐标。

缺库记录为 reference_missing，错误输入在批处理中记作 input_error。两者都保留行号，不能作为阴性结果。单样本格式错误直接报错。对新增方案的 NPZ 还要求有匹配的 reference_id，推荐直接使用样本目录。资产核验信息在 assets/extra.json。单个研究内应固定参考文件及版本。

## 直接交接

在 fat04 切换至 /datapool/home/lijr/hapMLST_B62_open_20261221/B62，或进入解压后的 B62 目录。下列示例只读打包的模拟样本。

```bash
sha256sum -c SHA256SUMS
python3 b62.py --scope locked --mode general --manifest example/manifest.tsv
python3 b62.py --scope locked --mode general --species ecoli --sample-dir example/partial
```

首条预测命令的参考输出为 example/manifest_expected.tsv。其他 agent 在独立工作目录准备清单和输出文件。以下是新样本调用模板，传入实际路径后再运行。

```bash
python3 b62.py --scope full --mode general --manifest "$MANIFEST" --out "$NEW_TSV"
```

清单以制表符分隔，表头为 sample、species、path。path 为单样本输出目录、其 tmp 目录或兼容的 NPZ。相对路径按清单所在目录解析。sample 必须与输入文件中的 ID 完全一致。多物种或重复检测可以有多行，manifest_row 从 1 开始，作为原始输入行号。输出文件只新建，不覆盖。多 ST 会有多行，请按 manifest_row 统计分母。不要只收集成功的输出。命令返回 2 表示清单中存在 input_error，记录仍然已经写入，具体错误参见 stderr。清单为空或单样本文件格式错误会报错。

| 选项 | 含义 |
|---|---|
| --scope locked | 模拟留出复核。论文比较使用 locked/general。 |
| --scope full | 使用原 2,259 份模拟数据训练的研究版，供新数据使用，禁止用作该模拟库的留出成绩。 |
| --mode general | 四物种合并训练的通用权重，默认。 |
| --mode weighted | 原四方案使用各自的专用对照权重，其余使用通用权重。两版均沿用原低丰度加权。 |
| --species | 可使用上表别名、完整方案名或外接参考方案。 |

## 输入规则

- 读取此前的 s01_<sample>.<code>.pos_freq。支持记录稀疏与显式零深度，缺失列没有观测权重。按参考坐标合并等位基因，若某个坐标等位基因行只出现一部分，则整个坐标屏蔽。非法计数、重复参考列、同一坐标深度冲突、非空且没有任何匹配列等情况返回输入错误。空观测文件记录 no_coverage；找不到文件属于 input_error。使用前应核对 assets/index.json 对应的参考库版本，稀疏文件本身无法证明参考一致。
- 完整观测时读取同前缀的 s02_<sample>.<code>.first.res。该文件丢失、为空或覆盖不全时按 input_status 记录。覆盖不全时一律不复用 S02，在观测计数上重算特征，避免原始完整候选表泄漏信息。无原版 EM 前置依赖，不直接读取 FASTQ 或 BAM。
- --input 兼容示例 NPZ。schema 为 expanded37_joint25，含 species、sample、ids、x、n、b。计数按原参考列顺序且已翻转。部分覆盖的 NPZ 忽略缓存候选及 x，重算特征。Python 直接调用建议使用 b62.run_one(species, path, scope, mode, is_npz=False)。低层 predict() 假设调用方已正确重算输入。
- 当前 JSON 推理使用 NumPy、SciPy、threadpoolctl。依赖验证版本见 requirements-tested.txt。模型在 models/{locked,full}/，JSON 与原生 joblib 两种格式，manifest.json 为原权重版本及指纹。只对可信的 joblib 使用原训练环境加载。

## 结果解释

原有 ST、prob、relative_abundance 保留为候选、分类评分、选中集合下的条件丰度。零观测、缺库与错误记录为 NA。不要对含歧义的结果默认按唯一 ST 解读。sample_flag 是原 EM 标记，单看 ok 不代表已排除歧义。

| 字段 | 定义 |
|---|---|
| confidence | 每条候选的规则化证据等级。不是概率或临床判定。 |
| sample_confidence | 整份样本中最保守的判定。存在任一无法分辨的 ST 时标为 unresolved。 |
| breadth / covered_sites / target_sites | 独立参考坐标中深度大于零的比例、数量和总数。mean_depth 含零深度坐标。 |
| covered_loci / locus_breadths | 有任意有效坐标的基因座数和按各方案参考区间顺序排列的覆盖比例。 |
| reference_equivalent_STs / equivalent_STs | 包含本人在内，分别在完整库和当前观测列上与候选完全相同的参考 ST 数。 |
| tie_source | none、reference、coverage、both 分别为无重合、固有重合、覆盖缺失新增重合、两者并存。 |
| confidence_reason / input_status | 证据分级原因及输入处理路径。 |
| resolved_ST / resolved_relative_abundance | 仅在整份结果都通过保守判定时填入，否则全样本为 NA。保留原始候选供审阅。 |

等级规则按以下优先顺序应用。覆盖比例按三位小数判断。各界值是预设描述分档，未在外部数据校准。

1. unavailable 表示无可用输出，见 status 中 no_coverage、reference_missing、input_error 等原因。
2. unresolved 表示存在可观测列完全相同的参考项，或 EM 结果存在非唯一分配或拟合检查告警。样本状态 ambiguous。此类结果不属于高、中、低的正确率排序。
3. low 表示存在整基因缺失、覆盖广度低于 50% 或近零组分。样本状态 partial。
4. moderate 表示通过前述检查，但广度低于 90%、平均深度低于 10、候选评分低于 0.5、缺失 S02 文件或不完整坐标被屏蔽。
5. high 表示未触发上述规则。全样本仅含 high 或 moderate 时状态 estimated。组分条件丰度均值不代表分类准确率。字段 resolved 仅表示通过本次规则，不能保证绝对正确。

## 模拟复核

原服务器 Git 仓库内可读取父版本 reference/ 与归档模拟缓存。下列命令应在单独克隆中操作，勿改动发布目录。推理无需执行。检查脚本只使用模拟样本。

```bash
cd B62
sha256sum -c ../reference/inputs.sha256
python3 tools/sim_breadth.py ../simulation_predictions.jsonl
python3 tools/score_breadth.py ../simulation_predictions.jsonl validation/breadth
python3 tools/test_breadth.py
```

汇总表的 reported、all_F1、all_joint05 指使用 resolved 列并以全部样本作分母。raw_ 开头的列按保留的原始候选计算。分级依据是描述性的，不应把缺失模拟与真实验证混合报告。

## 跨物种复核

在 Git 克隆中进入 B62，运行 python3 tools/test_open.py 可用人工计数核验 6 套补充方案及 1 套临时外接方案。使用原服务器模拟缓存和完整 Git 仓库可依次运行 python3 tools/loso.py 和 python3 tools/loso_summary.py。前者依赖 Linux 分叉进程，默认 8 个工作进程，可设 JOBS 调整。验证仅重新拟合评估用模型，不改变发布权重。结果位于 validation/loso。请在独立克隆中重算，避免修改固定版本。
