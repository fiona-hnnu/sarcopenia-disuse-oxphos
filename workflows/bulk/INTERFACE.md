# Sarcopenia workflow interface

Use the Linux bulk environment in workflows/envs/bulk. The four stages are B1 (read prepared expression data), B2 (derive signatures), B3 (cohort comparison and pooling) and B4 (calibration). Inspect their parameter templates and schemas before selecting a run, then run the corresponding Nextflow entry point. For example, after producing B1 and B2 outputs, run `nextflow run workflows/bulk/b3.nf -params-file parameters/B3_MAIN.json`. Obtain the 17 source series listed in manuscript Table 1 from GEO and the gene sets from their providers. The GEO-specific preprocessing scripts, 51 prepared expression or annotation tables, design tables, MSigDB/KEGG membership lists, and pre-freeze power simulation are outside this distribution. Rebuilding the study inputs requires additional preparation beyond these four entry points.

Each contract below is a public port inventory derived from the historical controller specification. Nextflow reads its own accompanying schema for parameter validation. The inventory documents the command, required tables and output ports. The scripts in bin implement the scientific checks.

## workflows/bulk/b1.nf

Inputs: expr_datasets, samples, expr_files. Outputs: b1_bundle, b1_status, software_versions. See b1.contract.json for required columns and identity keys.

## workflows/bulk/b2.nf

Inputs: b1_bundle, contrasts, exclusion. Outputs: signature, meta, b2_status, software_versions. See b2.contract.json for required columns and identity keys.

## workflows/bulk/b3.nf

Inputs: b1_bundle, signature, gene_sets, cohorts, exclusion, resample_index, random_sets. Outputs: cohort_results, pooled_results, b3_status, software_versions. See b3.contract.json for required columns and identity keys.

## workflows/bulk/b4.nf

Inputs: b1_bundle, signature, exclusion, measures, calib_groups. Outputs: calibration, b4_status, software_versions. See b4.contract.json for required columns and identity keys.

## Coverage and pooling

Both primary specifications checked signature and outcome coverage. Interface step 9 marks inadequate reference-set coverage as low_coverage. Section 3.4 admits only in_pool cohorts with status ok. B3 followed those rules; GSE167186 therefore did not enter the pool. The source excerpts in Additional file 1 accompany the manuscript.

## Technical definitions

The following technical extracts retain historical section numbers for cross-reference. Parameter files provide the exact per-run settings.

## 0 通用约定

- 输入全部是登记产物，由计划的输入绑定给出，不读未登记路径；Nextflow 离线运行。
- 表格为制表符分隔、UTF-8、首行列名。浮点数写成 R 的 `sprintf("%.15g", x)`（不要用不带 `width = 1` 的 `formatC`，它会左补空格）；缺失写 `NA`；输出中出现 Inf 或 NaN 即报错（第 3.3 节明说剔除的除外）。逻辑值写 `true`、`false`。多值单元格用半角分号分隔。
- 排序：凡说“字节序”，按 UTF-8 字节序（R 用 `sort(..., method = "radix")` 或 C 区域）。Entrez 基因号在排序和平局里一律按整数；对齐两份实现时把它当字符串键。每张输出表按身份键升序（字符串键按字节序、Entrez 按整数）；没有数据行的表也写表头。
- 随机数：每次 `set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")`；抽样只用 `sample.int`，从向量里抽一个元素写成 `x[sample.int(length(x), 1)]`。
- 软件版本：以 `workflows/envs/bulk/` 锁文件为准（Bioconductor 3.22 及其中的 edgeR、limma、singscore、metafor、org.Hs.eg.db）。独立复算方可以直接调用这些包作原语；D 的打分（第 3.2 节第 5 步）无论用什么语言复算都调用 singscore。

## 1 B1 读入与统一

### 1.1 输入

| 端口 | 内容 |
| --- | --- |
| expr_files | 各数据集的公开处理后文件（计数表、芯片的 series matrix、平台注释表），原样登记 |
| expr_datasets（TSV） | 每个数据集一行：`dataset_id`、`gse`、`platform_kind`（`rnaseq_counts`、`rnaseq_normalized`、`array_log2`）、`expr_path`（相对 expr_datasets 表所在目录的路径，不得越出该目录，须指向 expr_files 中登记给该数据集的产物里的文件，由契约在准入时核对；多个文件用分号分隔，按列拼接）、`expr_format`（见 1.3）、`value_transform`（`none`、`log2`、`log2p1`）、`skip_lines`（整数，默认 0：读入前跳过的行数，多文件时每个文件都跳；用于 GSE186045 首行的标题行）、`feature_id_type`（`ensembl`、`symbol`、`entrez`、`symbol_entrez`、`probe`）、`annotation_path`（芯片必填，其余 NA）、`annotation_mode`（`columns` 或 `gene_assignment`，芯片用）、`annotation_entrez_col`、`annotation_symbol_col`（`columns` 模式用，没有的写 NA）、`annotation_assignment_col`（`gene_assignment` 模式用） |
| samples（TSV） | 每个样本一行，见 1.2。按 GEO 元数据写成，作为派生输入随冻结绑定 |

### 1.2 samples 的列

`dataset_id`、`sample_id`（GSM 号）、`matrix_column`（表达文件里的列名）、`include`（true、false）、`subject_id`、`subject_status`（documented、inferred、NA）、`group`、`timepoint`、`arm`、`age`（数值或 NA）、`sex`（F、M、NA）、`tech_rep_of`（技术重复指向的 `sample_id`，否则 NA），以及标定用的体能列（列名 `m_<名称>`，数值或 NA）。`group`、`timepoint`、`arm` 的取值由设计会话在冻结计划里逐数据集写定，流程只按字符串匹配。

可选列 `exclude_reason`（0.2.18）：`include` 为 false 的行写不纳入的原因（自由文本，或 NA），`include` 为 true 的行须为 NA。同一受试者的重复样本用 `include=false` 去掉时（3.10 第 1 条），须写 `同一受试者的重复样本`；写了这一句的行，`subject_id` 须是同一数据集某个纳入样本的受试者。不满足即报错（准入时输入解析程序与 B1 运行时都核对，错误码 `subject_unit`）。B1 把写这一句的行数记进 `counts.json` 的 `n_excluded_same_subject`（1.5），状态文件逐数据集列出，份数大于 0 时写进状态文件的 `reason`，交付数量账里由此单列。没有这一列等于全写 NA。

### 1.3 读入格式

- `expr_format`：`tsv_genes_by_samples`（首列为特征，其余各列为样本，制表符或逗号分隔按扩展名 `.tsv`/`.txt`/`.csv` 判断，可带 `.gz`；首行为表头）或 `geo_series_matrix`（读 `!series_matrix_table_begin` 与 `_end` 之间的表）。`expr_path` 有多个文件时，各文件首列须逐行相同（同样的特征、同样的顺序），否则报错；按列拼接，样本列名不得重复。双引号为引号字符（三种格式都去掉后再取值）；空单元格和 `NA`（带不带引号都算）为缺失值，其他非数值写法按坏值报错（0.2.19，第 08 轮第 5 条）。
- `rnaseq_counts`：数值须全为非负整数，否则报错；不做取整；`value_transform` 须为 `none`。
- `rnaseq_normalized`（TPM、CPM、归一化计数等）与 `array_log2`：按 `value_transform` 变换（`log2` 要求全部数值大于 0；`log2p1` 要求非负），之后的值作为 log2 尺度表达。变换后全体数值的最大值须 ≤ 25、中位数须在 [0, 16] 内，否则报错（防止把线性值或对数比值当成对数表达）。
- 以上数值核对只针对 `include` 为 true 的样本列（含技术重复的来源列），在映射之前的全部特征行上做（含汇总行）；`include` 为 false 的列和没有被引用的列不核；芯片与归一化数据的缺失值不参与最大值、中位数和“大于 0、非负”的判断（0.2.19，第 08 轮第 1 条）。
- `feature_id_type`：`symbol_entrez` 为 `符号|Entrez` 形式，取最后一个竖线之后的部分为 Entrez（不在 `keys` 中的算映射不上，不回落到符号）；没有竖线的行按符号映射（0.2.19，第 08 轮第 10 条）。
- 芯片注释文件：有 `!platform_table_begin` 与 `!platform_table_end` 标记的（GEO SOFT 格式）只读两者之间的表，没有标记的按普通表格读。探针号取注释表的首列（SOFT 格式为标记之间的表的首列），与表达文件首列逐字匹配；没有标记的文件首行即表头，不跳过 `#` 开头的行（0.2.19，第 08 轮第 2 条）。`columns` 模式见下；`gene_assignment` 模式（Affymetrix 转录簇平台）把该列按 `///` 切成多条记录，每条按 `//` 切分、去空格，取第 5 段为 Entrez（不是正整数或不在 `keys(org.Hs.eg.db, "ENTREZID")` 中的记录略过；没有有效记录的探针算映射不上，不回落；0.2.19，第 08 轮第 4 条），一个探针得到的不同 Entrez 多于一个算一对多。`columns` 模式：Entrez 列按 `///` 和 `;` 切分并去空格，多于一个号算一对多；某探针的 Entrez 单元格为空时才回落到符号列；符号列同样按 `///` 和 `;` 切分、去空格，各段按 1.4 第 1 步映射（含别名回落），取并集，多于一个号算一对多，一个也没有算映射不上（0.2.19，第 08 轮第 3 条）；注释给的 Entrez 号不在 `org.Hs.eg.db` 中的算映射不上，不再回落。
- `include` 为 true 的样本在文件里找不到、文件列名重复、同一列被两行引用，都报错。没有被 samples 任何一行（不论 `include`）引用的列计入 `n_columns_extra` 并忽略；首列不计。

### 1.4 映射与合并

依次：

2. 一个特征映射到多个 Entrez 的丢掉（`n_multimapped`）；映射不上的丢掉（`n_unmapped`）。

### 1.5 输出（每个数据集）

- `b1/<dataset_id>/expr.tsv`：首列 `entrez`，其余为保留的样本（列名用 `sample_id`，按字节序）；`rnaseq_counts` 是计数，其余是变换后的 log2 值。
- `b1/<dataset_id>/counts.json`：`n_features_read`、`n_unmapped`、`n_multimapped`、`n_missing_value`、`n_collapsed`、`n_kept`（前五项与 `n_kept` 之和等于 `n_features_read`，每个特征只计入第一个剔除它的步骤）；`n_columns_extra`、`n_tech_rep_merged`、`n_alias_mapped`、`n_excluded_same_subject`（0.2.18，见 1.2；无条件写出，没有这类样本时为 0。B1 状态文件逐数据集同样多这一项。samples 不带 `exclude_reason` 列时，除这一项外 B1 的输出与 0.2.17 相同；带这一列时 `samples.tsv` 也带这一列）、`orgdb_version`、`platform_kind`。

## 2 B2 签名

### 2.1 输入与参数


| 参数 | 类型与范围 | 默认 |
| --- | --- | --- |
| `signature_id` | 字符串 | — |
| `design` | `paired` 或 `two_group` | — |
| `contrasts`（TSV，随计划登记） | 每个数据集一行：`dataset_id`、`level_ref`、`level_test`、`by`（paired 时为 `timepoint`，two_group 时为 `group`）、`arm_filter`（只用该 arm 的样本，NA 为不限）、`n_units`、`pairing`（`documented_subject_field`、`inferred_from_title`，two_group 写 NA）、`tissue`；另有 `subset` 列（0.2.17，见 2.6） | — |
| `main_signature` | 布尔 | false |
| `n_genes` | 整数，10–1000 | 100 |
| `present_num`、`present_den` | 正整数，num ≤ den | 7、10 |
| `agree_num`、`agree_den` | 正整数，num ≤ den | 2、3 |
| `single_q` | 数值，(0, 1) | 0.05 |


### 2.2 取样本

1. 先按 `arm_filter`，再只留 `<by>` 等于 `level_ref` 或 `level_test` 的样本；其他水平的样本去掉并计入 `n_other_level`，不算“不成对”。

### 2.3 逐数据集的差异

- 因子：`<by>` 为 `factor(levels = c(level_ref, level_test))`；`subject_id` 的水平按字节序。设计矩阵 paired 为 `~ subject_id + <by>`，two_group 为 `~ <by>`；取 `<by>` 为 `level_test` 的系数。
- `rnaseq_counts`：在第 2.2 节保留的样本上 `DGEList(counts)`（lib.size 取 B1 `expr.tsv` 的列和）→ `keep <- filterByExpr(y, group = <by>)`（默认参数）→ `y <- y[keep, , keep.lib.sizes = FALSE]` → `calcNormFactors(y, method = "TMM")` → `voom(y, design)` → `lmFit` → `eBayes`（默认参数）。`array_log2`：直接 `lmFit` → `eBayes`（默认参数）。`rnaseq_normalized`：只留在保留样本上均值 ≥ 1 的基因，再 `lmFit` → `eBayes(trend = TRUE)`。
- “测到”：`rnaseq_counts` 为通过 `filterByExpr`，`rnaseq_normalized` 为通过上述均值过滤，芯片为在 B1 输出中。

### 2.4 合并与选基因

- 数据集数 K ≥ 2：Z_meta = Σ w_i·z_i / √(Σ w_i²)，w_i = √n_units，只对测到该基因的数据集求和。候选（全部用整数比较）：`present_den × n_present ≥ present_num × K`，且 `agree_den × n_sign_agree ≥ agree_num × n_present`；z_i 与 Z_meta 同号才算（z_i = 0 不算同号）。
- K = 1：Z_meta = z；候选为 q < `single_q`。
- 全版：候选按 Z_meta 降序取前 `n_genes` 个正值为上调集，按升序取前 `n_genes` 个负值为下调集；平局按 Entrez 升序。剔除版：先去掉 `exclusion` 中的基因再选。不足 `n_genes` 的有多少取多少，并在汇总里记。

### 2.5 输出

- `b2/per_dataset/<dataset_id>.tsv`（键 `entrez`）：`logfc`、`ave_expr`、`t`、`df_total`、`p`、`q`、`z`、`detected`。
- `b2/meta.tsv`（键 `entrez`）：`z_meta`、`n_present`、`n_sign_agree`、`candidate`、`excluded`。
- `b2/signature.tsv`（键 `version`、`direction`、`entrez`）：`version` 为 `full` 或 `excl`，`direction` 为 `up` 或 `down`，加 `rank`、`z_meta`。

### 2.6 设计表的 `subset` 列（0.2.17）

contrasts（2.1）与 cohorts（3.1）都有一列 `subset`：

- 同一张表里一个数据集仍只有一行；要同时用主定义和子集，拆成两个节点。
- 输入解析程序的人数核对（2.1、3.1）按这一行写的定义列数，所以子集行按子集的定义数；定义列是否等于子集登记的定义，由事实绑定核对。

## 3 B3 解释比例

### 3.1 输入与参数


| 参数 | 类型与范围 | 默认 |
| --- | --- | --- |
| `signature_version` | `full` 或 `excl` | `excl` |
| `outcome_set` | 字符串，须在 gene_sets 中 | `HALLMARK_OXIDATIVE_PHOSPHORYLATION` |
| `fiber_covariate` | 布尔 | false |
| `coverage_min` | 数值，(0, 1] | 0.8 |
| `min_group_n` | 整数，≥ 2 | 5 |
| `n_boot` | 整数，≥ 100 | 2000 |
| `seed_boot` | 整数 | — |
| `max_void_frac` | 数值，[0, 1) | 0.05 |
| `n_null` | 整数，0–10000（0 为不做零分布） | 0 |
| `seed_null` | 整数 | — |


### 3.2 每个队列的计算（点估计）


**组内标准化**（下文“标准化”都指这个）：对一个样本向量 x 与其分组，均值 m 取全体均值；s = √(Σ_g Σ_{i∈g} (x_i − m_g)² / (n − 2))，m_g 为组均值，n 为样本数；z = (x − m)/s。重抽时按多重集计算（重复抽中的样本按次数计入 m、m_g、s 和 n）。

1. 表达层：`rnaseq_counts` 在纳入样本上按第 2.3 节的写法 `DGEList` → `filterByExpr(y, group = G)` → `keep.lib.sizes = FALSE` → TMM → `edgeR::cpm(y, log = TRUE)`（默认 `prior.count = 2`）；U = 通过过滤的基因。`rnaseq_normalized`：B1 的 log2 值，U = 纳入样本上均值 ≥ 1 的基因。芯片：log2 值，U = 全部基因。只在全部纳入样本上做一次，自助法不重做。
2. 排秩全集：`excl` 版为 U 去掉 `exclusion`，记 R；`full` 版 R = U。
3. 覆盖率：签名上调集、下调集与 R 的交集，结局集（启用时还有两个纤维集）与 U 的交集，各占该集大小（签名为 `signature.tsv` 中该版本该方向的基因数；基因集为 gene_sets 中该名称的不重复 Entrez 数）的比例。结局集和纤维集中在全部纳入样本上标准差为 0 的基因先从该队列的集合里去掉，按未覆盖计。任一项低于 `coverage_min`：`status` 记 `low_coverage`（写明哪一项），不算 P，不进合并。
4. Y：结局集 ∩ U 中每个基因做标准化，按样本取平均，再对 Y 做标准化。
5. D：`singscore::simpleScore(singscore::rankGenes(E_R), upSet, downSet, centerScore = TRUE, knownDirection = TRUE)$TotalScore`，E_R 为第 1 步的表达值在 R 上的子矩阵，`rankGenes` 用默认参数，上下集取与 R 的交集。未标准化的值记 `d_raw`，再对 D 做标准化。
6. 纤维分数（启用时）：`FIBER_SLOW` ∩ U 各基因标准化后的样本均值减去 `FIBER_FAST` ∩ U 的，再标准化。
7. 两个模型（`lm`）：Y ~ G + 协变量（+ 纤维分数）；Y ~ G + D + 协变量（+ 纤维分数）。`age` 为线性项，`sex` 为 `factor(sex, levels = c("F", "M"))`，无交互。β_T、β_A 取 G 的系数，δ = β_T − β_A，P = δ / β_T。
8. ρ：Y 与 D 在给定 G 和协变量（+ 纤维分数）下的偏相关，即 `lm(Y ~ G + 协变量…)` 与 `lm(D ~ G + 协变量…)` 两组残差的 Pearson 相关 Σ e_Y e_D / √(Σ e_Y² Σ e_D²)。κ = P / ρ²（ρ = 0 时 κ 为 NA）。
9. 线粒体代理参照：参照集 = `exclusion` 中不属于结局集的基因 ∩ U（覆盖率按 3.2 第 3 步同样核对，分母为 `exclusion` 中不属于结局集的不重复 Entrez 数，低于 `coverage_min` 记 `low_coverage`）。参照分数 M 的算法同 Y（第 4 步：基因内标准化、取平均、再标准化）。把 M 代替 D 放进第 7、8 步，得 P_ref、ρ_ref、κ_ref；相对 κ：κ_rel = κ / κ_ref。纯粹作为线粒体含量代理的签名，κ 等于 1/ρ²(线粒体含量, Y) 而不是 1（取决于 Y 里还有多少别的成分，如纤维类型），κ_ref 正是这个基准，所以判读看 κ_rel，κ 只作描述。

### 3.3 自助法

- 每轮：用重抽的多重集重做第 3、4、5、6 步的标准化（第 1、2 步和 `d_raw` 不变；第 3 步只核对不重新剔除基因），再拟合两个模型并算 ρ（残差按多重集计）；M 同样重做标准化，算 P_ref、ρ_ref。
- 作废：模型矩阵 `qr(X, tol = 1e-7)$rank < ncol(X)`，或任一用到的标准化（结局集和纤维集各基因、Y、D、纤维分数）分母为 0。“分母为 0”按精确判断：该向量在每一组内全部相等（不看浮点算出的离差平方和是否恰为 0）；第 3.2 节第 3 步“标准差为 0”同样按此判断。作废数照报。进合并的队列作废数 > `max_void_frac × n_boot` 时 `status` 记 `void_exceeded`，节点非零退出；不进合并的队列只记不退出。
- 逐队列区间：β_T、β_A、δ、ρ 取有效轮的 type 7 分位（0.025、0.975）；P 的分位另剔除 β_T\* = 0 的轮并计入 `n_p_inf`；κ 的分位再剔除 ρ\* = 0 的轮。β_T、δ 的自助法方差 v_T、v_δ 取有效轮的样本方差（分母 n − 1）。

### 3.4 合并

- 进合并的队列：`in_pool` 为 true 且 `status` 为 ok。少于 2 个时不合并，汇总写原因；2 个照常做，汇总记 k。
- β_T：`metafor::rma(yi = β_T, vi = v_T, method = "REML", control = list(threshold = 1e-12, maxiter = 1000))` 得 μ_T、τ²_T、Q、Q 的 P、I²；同样设置另做 `test = "knha"`（门槛用）与 `test = "adhoc"` 取区间，Wald 区间取 REML 默认结果；三种都写出，只用 knha 判门槛。
- 权重 w_i = 1/(v_T,i + τ²_T)。合并 δ = Σ w_i δ_i / Σ w_i；合并 β_A = μ_T − 合并 δ；**合并 P = 合并 δ / μ_T**。
- δ 另做同样设置的 REML（vi = v_δ），只报 μ_δ、τ²_δ、Q、Q 的 P、I² 和 `knha` 区间（另报 `adhoc` 区间）。旧定义 μ_δ / μ_T 另报为 `p_pooled_sepw`，只作描述。
- 合并 ρ² = Σ w_i ρ_i² / Σ w_i（同一套 w）；合并 κ = 合并 P / 合并 ρ²。参照分数同样：合并 δ_ref = Σ w_i δ_ref,i / Σ w_i，合并 P_ref = 合并 δ_ref / μ_T，合并 ρ_ref² 同上，合并 κ_ref = 合并 P_ref / 合并 ρ_ref²；合并 κ_rel = 合并 κ / 合并 κ_ref。
- 任一 τ² > 0 时 `heterogeneity_present` = true。
- 联合自助法：第 b 轮取各合并队列第 b 轮的 β_T\*、δ\*；任一合并队列该轮作废，该轮联合结果作废并计数，联合作废数 > `max_void_frac × n_boot` 时非零退出。合并 β_T\* = Σ w_i β_T,i\* / Σ w_i，合并 δ\* 同样，w_i 固定为主分析的值；合并 β_A\* = 合并 β_T\* − 合并 δ\*，P\* = 合并 δ\* / 合并 β_T\*（合并 β_T\* = 0 的轮只在 P 和 κ 的分位里剔除并计数），合并 ρ²\* = Σ w_i ρ_i\*² / Σ w_i，κ\* = P\* / 合并 ρ²\*，κ_ref\*、κ_rel\* 同样算（任一无定义的轮在 κ_rel 的分位里剔除并计入 `n_kappa_na_joint`）。合并 δ、β_A、P、κ、κ_ref、κ_rel 的区间取 type 7 分位；这是“队列内抽样区间”，不含队列间异质性。

### 3.5 报告门槛

- 逐队列：β_T 自助法区间上限 < 0 时 `p_reportable` = true。
- 合并：β_T 的 `knha` 区间上限 < 0 时 `pooled_p_reportable` = true（0.2.14 起；此前为 adhoc）。
- 不满足时 P 照写（供对数），下游报告只能写“未检出，比例不作解释”。

### 3.6 零分布（只在 `n_null` > 0 时）

- U\* = 各合并队列 U 的交集，去掉 `exclusion`。
- 分层变量 e（在全部纳入样本、主分析上算，不随自助法变）：每个合并队列内，取 U\* 各基因第 1 步表达值的样本均值，换成它在 U\* 上的百分位秩（`rank(ties.method = "average") / |U*|`），再在队列间平均。按 e 的十分位分层，断点 `quantile(e, probs = seq(0, 1, 0.1), type = 7)`，`cut(e, breaks, include.lowest = TRUE, right = TRUE, labels = 1:10)`；断点有重复时报错。
- 抽法：真实签名的上调集、下调集先各取与 U\* 的交集。`set.seed(seed_null)` 后抽第 1 到第 `n_null` 组。每组先按 `rank` 升序为上调集的每个基因抽一个，再同样抽下调集：候选池为同一层中本组尚未抽中的 U\* 基因（不排除真实签名基因），按 Entrez 升序排列，`pool[sample.int(length(pool), 1)]`；某层抽空即报错。随机集不做覆盖率核对。
- 每组随机签名：各合并队列按第 3.2 节第 2、5 步打分（R = U 去掉 `exclusion`），只算 δ 点估计；合并 δ_null = Σ w_i δ_i / Σ w_i（主分析的 w），P_null = 合并 δ_null / μ_T。
- 观测值的可比版本：把真实签名限制到 U\* 后在各合并队列重算 δ，按同样的 w 合并，得 `p_pooled_ustar`。零分布只与它比较；主要估计量仍是 `p_pooled`。
- 报：`null_q95`（type 7 的 0.95 分位）、`null_frac_ge_obs`（P_null ≥ `p_pooled_ustar` 的比例）、`null_obs_above_95`（`p_pooled_ustar` > `null_q95`，严格大于）。

### 3.7 外部输入与对数用的输出

- `resample_index`（可选，TSV；自己生成时也写出 `b3/resample_index.tsv`）：`cohort_id`、`round`、`sample_id`、`times`（没抽中的可不写）。须覆盖全部 `status` 不是 `low_coverage` 的队列，`round` 恰为 1…`n_boot`，`sample_id` 必须是该队列的纳入样本，每轮每组 `times` 之和等于该组样本数；否则报错。
- `random_sets`（可选，TSV；自己生成时也写出 `b3/random_sets.tsv`）：`set_index`、`direction`、`rank`、`entrez`。读入时只核对：每组每个方向的基因数等于“真实签名 ∩ U\*”的大小；组内上下合计无重复；全部在 U\* 内。分层是否匹配不在读入时核，由生成方保证，靠 `null_strata.tsv` 复核。

### 3.8 输出

- `b3/cohorts.tsv`（键 `cohort_id`）：`n_case`、`n_control`、`covariates`、`n_universe`、`n_rank_universe`、`cov_up`、`cov_down`、`cov_outcome`、`cov_fiber_slow`、`cov_fiber_fast`（未启用为 NA）、`status`（ok、low_coverage、small_group、void_exceeded）、`status_detail`、`beta_t`、`beta_a`、`delta`、`p`、`rho`、`kappa`、`p_ref`、`rho_ref`、`kappa_ref`、`kappa_rel`、十者的 `_lo`、`_hi`、`cov_ref`、`var_beta_t`、`var_delta`、`n_void`、`n_p_inf`、`p_reportable`。
- `b3/pooled.tsv`（单行）：`k`、`mu_t`、`mu_t_knha_lo`、`mu_t_knha_hi`、`mu_t_adhoc_lo`、`mu_t_adhoc_hi`、`mu_t_wald_lo`、`mu_t_wald_hi`、`tau2_t`、`q_t`、`q_p_t`、`i2_t`、`delta_pooled`、`delta_pooled_lo`、`delta_pooled_hi`、`beta_a_pooled`、`beta_a_pooled_lo`、`beta_a_pooled_hi`、`p_pooled`、`p_pooled_lo`、`p_pooled_hi`、`p_pooled_sepw`、`mu_delta`、`mu_delta_knha_lo`、`mu_delta_knha_hi`、`mu_delta_adhoc_lo`、`mu_delta_adhoc_hi`、`tau2_delta`、`q_delta`、`q_p_delta`、`i2_delta`、`heterogeneity_present`、`n_void_joint`、`n_p_inf_joint`、`pooled_p_reportable`、`p_pooled_ustar`、`rho2_pooled`、`rho2_pooled_lo`、`rho2_pooled_hi`、`kappa_pooled`、`kappa_pooled_lo`、`kappa_pooled_hi`、`p_ref_pooled`、`kappa_ref_pooled`、`kappa_ref_pooled_lo`、`kappa_ref_pooled_hi`、`kappa_rel_pooled`、`kappa_rel_pooled_lo`、`kappa_rel_pooled_hi`、`n_kappa_na_joint`、`null_q95`、`null_frac_ge_obs`、`null_obs_above_95`（没做零分布的写 NA），末列 `signature_main`（3.9 第 24 条）。
- `b3/null.tsv`（键 `set_index`）：`delta_pooled`、`p_null`。没做时只写表头。
- `b3/null_strata.tsv`（键 `entrez`，只在做零分布时）：`e`、`decile`。
- `b3/universe/<cohort_id>.tsv`：一列 `entrez`，为该队列的 U。
- `b3/scores/<cohort_id>.tsv`（键 `sample_id`）：`g`、`y`、`m`、`d_raw`、`d`、`fiber`（未启用为 NA），全样本上的值。
- `b3/boot/<cohort_id>.tsv`（键 `round`）：`valid`、`beta_t`、`beta_a`、`delta`、`p`、`rho`、`delta_ref`、`rho_ref`。

### 3.9 补充读法

1. I² 用 metafor 输出的百分数。
2. 不进合并的队列作废超限时 `status` 不变，在 `status_detail` 里追加说明。
3. 自己写出的 `resample_index` 不含 `low_coverage` 队列。
4. `random_sets` 的 `rank` 是所匹配的真实签名基因的 rank；表按 `set_index`、`direction`（字节序）、`rank` 排序（不按身份键里的 Entrez）。
5. 合并 P 的分母用 `rma` 返回的 μ_T。
6. `b3/boot` 中作废轮和 β_T\* = 0 的轮，`p` 写 NA。
7. `heterogeneity_present` 取 τ² 严格大于 0。
8. B2 中 K = 1 时，测到且 z ≠ 0 的基因 `n_sign_agree` 记 1；在所有数据集都未测到的基因 `z_meta` 为 NA，不进候选。
9. B2 设了 `arm_filter` 时，arm 为 NA 的样本去掉。
10. 进合并的队列少于 2 个时不做零分布，零分布各量写 NA，状态文件写原因。
11. B4 中覆盖率不足、不计算的数据集照常消耗随机数（与 B3 一致），其 `rho`、`rho_lo`、`rho_hi`、`n_void` 写 NA，`n`（按受试者数，即消耗随机数用的那个 n）、`flip`、`primary`、`cov_up`、`cov_down` 照写（0.2.19，第 08 轮第 18 条）。
12. `round`、`set_index` 等整数键按数值升序。
13. `b3/universe/<cohort_id>.tsv` 全部队列都写，含 `low_coverage` 的。
14. `n_kappa_na_joint` 计有效联合轮里 κ\* 无定义的轮（合并 β_T\* = 0 或合并 ρ²\* = 0）；前一种也计入 `n_p_inf_joint`。
15. 某轮 ρ\* 无定义（残差平方和为 0）按“分母为 0”作废。
16. 逐队列 κ 的分位剔除 β_T\* = 0 与 ρ\* = 0 的轮，不另计数。
17. 第 7 节的重复模拟两方各在自己的生成器上做（实现方的属开发验证），每次 `n_boot` 取 2000。
18. 参照基因或 M 的标准化分母为 0、含 M 的模型不满秩、ρ_ref 无定义，都按作废处理，与 D 一致。
19. 逐队列分位：P_ref 剔除 β_T\* = 0 的轮；κ_ref 再剔除 ρ_ref\* = 0 的轮；κ_rel 剔除 κ 或 κ_ref 任一无定义的轮（含 δ_ref\* = 0）。都不另计数。
20. `n_kappa_na_joint` 计 κ\*、κ_ref\*、κ_rel\* 任一无定义的有效联合轮；κ 与 κ_ref 的分位各自只剔除自己无定义的轮。
21. `status_detail` 是给人看的自由文本，不进对数；对数只比 `status`。（独立复算第 05 轮）
22. 别名回落时“经 SYMBOL 已映射到的 Entrez”只算 SYMBOL 一对一映射成功的特征；SYMBOL 一对多而被丢掉的特征所指的 Entrez 不算。（实现方读法，0.2.12 确认）回落到符号列的探针同样适用；经注释 Entrez 列映射的探针不计入这个集合。这个集合在整个数据集上先算出，再判别名回落（0.2.19，第 08 轮第 3 条）。
23. B4：去掉 NA 后 n < 3 的指标，`rho`、区间与 `n_void` 都写 NA（`n_void` 一项 0.2.19，第 08 轮第 19 条），自助法不做、不消耗随机数以外的计算（随机数照 3.9 第 11 条消耗）；某轮“常数”按精确判断（全部相等），与 B3 一致；n ≤ 1 不得使程序报错。
24. B2 把 `main_signature` 写进 `b2/summary.json` 与状态文件；B3 把所用签名来源的这个值原样写进 `b3/pooled.tsv` 的 `signature_main`。主分析的 B3 节点只能接 `main_signature` 为 true 的 B2 节点，由设计会话在冻结前核对计划（不另设程序拦截）。
25. contrasts 的 `pairing` 一列记的是“配对是怎么来的”，接单里这一事实本身是 documented（值为 `documented_subject_field` 或 `inferred_from_title`），不把 `inferred_from_title` 记成事实状态 inferred；所以事实绑定只认 documented 不会挡住敏感性节点，主签名的拦截看值。`tissue` 仍只认 documented（肌肉未核实的数据集本版哪里都不用）。
26. 表达文件里的非基因汇总行（如 GSE186045 末行“-”/“SUM”）不另设剔除选项：按映射不上计入 `n_unmapped`，在冻结计划里逐份写明多算的行数。（0.2.13）
27. 签名为空：上调集或下调集大小为 0 时覆盖率记 0（分母为 0 不报错），该队列 `low_coverage`；全部队列 `low_coverage` 时节点 not_applicable，`reason` 写“上游签名为空”。（0.2.14）B4 同样处理：该方向覆盖率记 0，数据集不算，照常消耗随机数；全部数据集都不算时节点 not_applicable（0.2.19，第 08 轮第 22 条）。
28. B4 某指标在全部所选样本上 `signed` 或 `d_raw` 为常数（n ≥ 3）：`rho` 写 NA，自助法照做，常数向量的任何重抽仍是常数，所以每轮作废，`n_void` 等于 `n_boot`，区间写 NA；随机数的消耗与正常指标相同。这个指标不算“算出相关”（第 6 节）。“常数”按精确判断。（第 08 轮第 20 条）

### 3.10 每人一个样本（0.2.18）

B3 把每个纳入样本当作一个独立个体（3.2 的 n、组大小与自助法都按样本）。同一受试者的多份样本进了同一队列，人数、标准误与区间都会算错，而结果照样是 success（异常情况模拟 P1-1：两名病例的 `subject_id` 写成同一人，病例数照报 20；接单写 `one_sample_per_subject=false` 也不拦、不标暂定）。依据裁定 P1-1：

1. cohorts 加两列，是契约 0.3.0 的端口必需列。**流程不读这两列**：有没有这两列、写什么，B3 的输出都逐字节相同。
   - `one_sample_per_subject`：照抄接单该队列条目的 `one_sample_per_subject`，按第 0 节写 `true`、`false`，**不分大小写**（`True`、`TRUE` 同样收；待确认五项裁定第 3 项，“正式通道异常处理”批第 14 条落实：准入的事实绑定对接单的布尔值归一化，输入解析程序同样不分大小写；此前的版本只收 `True`、`False`）。事实状态（裁定第 4 项）：documented 与数据提供方说明（user_stated）照常；inferred 放行，B3 的结果标暂定；未知、矛盾阻断（`unknown_condition`），条目里没有这一项同样阻断。接单 0.6.0 的子集不登记这一项，带子集标签的行取条目一级的值。
   - `subject_aggregation`：计划对同一受试者的多份样本怎样处理。`NA` 表示没有声明。`b1_samples_table` 表示已在 samples 表里处理成每人一份进入 B1 输出：多出的样本用 `tech_rep_of` 并入同一受试者的那一份（RNA-seq 计数相加，其余取 log2 平均，即 1.4 第 4 步），或者设 `include=false`。用 `include=false` 去掉的，samples 的 `exclude_reason` 须写 `同一受试者的重复样本`，B1 把份数单列进 `counts.json` 与状态文件（1.2，裁定第 2 项）。怎样取舍、为什么，写进冻结决策卡。B3 本身不做聚合。
2. 准入时输入解析程序逐行核对，错误码 `subject_unit`。纳入样本指 B1 输出里 `tech_rep_of` 为 NA、`group` 属于 `case_level` 或 `control_level` 的样本（与 3.2 相同）：
   1. 两列的取值不在上面列出的范围内，拒绝。
   2. 纳入样本里同一个 `subject_id`（不计 NA）出现多于一次，拒绝，不论两列怎么写。聚合在 B1 之前就完成了，B1 输出里仍有重复，说明没有聚合。
   3. `one_sample_per_subject` 为 `False`，而 `subject_aggregation` 为 `NA`，拒绝。
   4. `subject_aggregation` 为 `b1_samples_table` 时，纳入样本都须有 `subject_id`（不是 NA），否则拒绝：没有受试者号，就核对不了每人一份。
   这四条在人数核对（3.1）之前做，某一行没通过就不再数这一行的人数。
3. 流程运行时：B3 在每个队列取定纳入样本后，同样核对第 2 条第 2 款，重复即非零退出。其余几款只在准入时核对。
4. 限度：只能查出 samples 表里写出来的同一受试者。受试者号写错，或写 NA 而实际一人多份的，工具查不出，要靠接单的 `one_sample_per_subject` 和冻结前的人工复核。`one_sample_per_subject` 为 `True` 而 `subject_aggregation` 写 `b1_samples_table` 不拒绝，只多做一次第 2 条第 4 款的核对。`exclude_reason` 只核对写了“同一受试者的重复样本”的行确有同一受试者的纳入样本，不核对没写原因的不纳入行是不是重复样本。

行为变化：0.2.17 及以前写成的 cohorts 须补这两列，才能在新提交上冻结；接单里“每人一个样本”为推断的队列，B3 结果从此标暂定（接单层原先只把它列为限制解释）；B3 与 B2 two_group（2.2 第 3 步）遇到同一受试者的多份样本，从准入通过、照常计数，改为拒绝；B1 的 `counts.json` 多一项 `n_excluded_same_subject`，状态文件逐数据集多一项（没有重复样本时为 0，`reason` 不变）。既有冻结与运行按所绑提交核验，不受影响。

## 4 B4 标定

输入：B1 标定数据集的输出；B2 的 `signature.tsv`；`exclusion`；`measures`（TSV：`dataset_id`、`measure`（samples 中的 `m_` 列名）、`flip`（true 表示越大越好、要翻号）、`primary`）；`calib_groups`（TSV：`dataset_id`、`group`，只用这些组的样本；可选列 `subject_aggregation`（0.2.18），见本节末）。参数 `signature_version`（默认 `excl`）、`coverage_min`（0.8）、`n_boot`（2000）、`seed_boot`。

- 每个数据集在 `calib_groups` 选出的全部样本上做一次：表达层同 3.2 第 1 步，但 `filterByExpr(y)` 不给 group；排秩全集同 3.2 第 2 步；上下集覆盖率任一低于 `coverage_min` 的数据集不算，记原因。D 用 `d_raw`（Spearman 与标准化无关）。各指标去掉 NA 后不重做过滤和打分。
- 每个指标：去掉该指标为 NA 的样本，signed = flip ? −值 : 值，`cor(d_raw, signed, method = "spearman")`。
- 自助法：`set.seed(seed_boot)` 后按 `dataset_id`、`measure` 字节序依次做；样本按 `sample_id` 字节序编号，每轮 `sample.int(n, n, replace = TRUE)`，n 为去掉 NA 后的样本数；某轮相关无法计算（任一边为常数）作废并计数；type 7 分位作区间。
  - 所选样本指 `tech_rep_of` 为 NA、`group` 属于 `calib_groups` 中该数据集各组的样本。上面的 n（含 n < 3 的判断与第 3.9 第 11 条消耗随机数的 n）都按受试者计：去掉该指标为 NA 的样本后，不同 `subject_id` 的个数，`subject_id` 为 NA 的样本各算一人。
  - 限度：同一人多份样本的点估计里，这个人的样本各算一个点，指标值在这些样本上通常相同；区间由整群重抽给出，点估计不另做按人平均。

## 5 流程自带的检查


下列情形非零退出：

- B3：第 3.1 节的核对不过；纳入样本里同一受试者多于一个样本（3.10 第 3 条，0.2.18）；`void_exceeded`（进合并的队列）或联合作废超限；外部输入不满足 3.7；十分位断点重复；零分布某层抽空。
- 各节点：输入表之间的引用断裂；输出出现 Inf、NaN。

## 6 结果类别

- B1、B2：有输出为 success。B2 四个集都空为 zero_findings。
- B3：至少一个队列算出点估计（含 small_group）为 success，不管 P 是否可报告；全部队列 `low_coverage` 为 not_applicable。
- B4：至少一个指标算出相关为 success，否则 not_applicable。
- 模块状态沿用 `tools/schemas/` 已有的 `module_status` 结构，写 `status/<节点>_status.json`，含 `result` 和非空 `reason`。运行成功条件：退出码为 0 且状态文件存在。

### 6.1 版本类产物（0.2.19）

- 每个 R 脚本收可选参数 `--versions <文件>`，在读完参数、开始分析之前写本进程的块：`R`（`R.version` 的 major.minor）与 `sessionInfo()$otherPkgs` 列出的全部已附加的包（脚本 `library()` 的包及其 Depends 带进来的包）各自的 `packageVersion`。只记已附加的包；只加载了命名空间的依赖不记，以环境锁为准。进程名由脚本写死：b1_read.R `B1_READ`、b1_status.R `B1_STATUS`、b2_signature.R `B2_SIGNATURE`、b3_explain.R `B3_EXPLAIN`、b4_calibrate.R `B4_CALIBRATE`。
- 入口的必需输出含这个文件：没有它不写状态文件，运行按失败处理。Bioconductor 发行版号与 Nextflow 插件不是运行自报，只按契约声明。

## 7 对数与容差（独立复算）

对数的输入：B3 对数时两方都用实现方的 B1 输出和同一份 `signature.tsv`；B2 单独对数。

- B3，读入同一份 `resample_index` 与 `random_sets`：逐样本分数、逐队列与合并的点估计、区间、零分布各量相对误差 ≤ 1e-6（接近 0 的量绝对误差 ≤ 1e-8）；τ²、I² 用绝对误差 ≤ 1e-6。
- B3，各用各的随机数：逐样本分数和逐队列点估计同上；合并的各量之差 ≤ 0.1 倍其联合自助法标准误；区间端点之差 ≤ 区间宽度的 10%；`frac_ge_obs` 之差 ≤ 3 × √(2p(1−p)/n_null) + 1/n_null。
- 合成数据对真值：真值为用植入签名、每组不少于 2 万样本、不少于 10 次重复的点估计平均；MC = 重复间标准差 / √重复数。B3 对真值时签名输入固定用植入签名。合并 P 的真值检查只用各队列参数相同的数据。容差 = 3 × √(MC² + SE²)，SE = 联合自助法 P\* 的 (0.84 分位 − 0.16 分位) / 2。
- 重复模拟：两方各在自己的生成器上，main 场景不少于 100 次重复，合并 P 估计均值与真值之差不超过 3 倍蒙特卡罗标准误（重复间标准差 / √重复数，与真值自身的 MC 合成），并报区间覆盖率；单次运行的真值容差只能查出大的偏差。

## 8 解释边界
