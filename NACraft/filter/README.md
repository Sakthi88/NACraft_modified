# Nucleic-acid secondary-structure and terminal-interface filter

方法版本：2026-09-24。用户确认的默认定义为 **2–4 个 helix，每个至少 3 对连续互补碱基**。
本模块是可选的、独立的 manifest 筛选阶段；不修改 Boltz、AF3、NA-MPNN 或序列优化代码，也不改变未启用此步骤的历史运行。

## 1. 工作流与适用范围

```text
所有 parent 和 NA-MPNN redesign 的实际序列
  -> 每条 RNA 的 SPOT-RNA、MXfold2、RNAfold 预测
  -> 至少一个预测器满足 helix + 两端尾长条件
  -> af3_input_candidates.csv（仅二级结构通过，接触仍待评估）
  -> AF3 复合物验证 / 已有复合物结构
  -> 同一预测器的两端尾部不是蛋白接触的主要区域
  -> 同一 AF3 模型的 ipTM、pLDDT、可选 target_RMSD 阈值
  -> 每条序列在通过条件的独立 seed 中取最大 pair ipTM、排序
```

生产流程应把 `af3_input_candidates.csv` 接到 AF3 的输入生成/提交阶段，而不是继续使用未筛选的原始 manifest。
本模块不自动提交 AF3，不取消已有任务，也不重算已完成的 AF3；对于已有验证数据，可直接进行后置评估。
这样避免改动各实验的提交器：设计与 NA-MPNN 结束后统一筛序列，AF3 指标收集后统一筛结构。
API 为 `pipeline.predict(...)` 和 `pipeline.evaluate(...)`；CLI 与 API 使用相同实现。

OGA 必须显式传 `--target OGA`：按实际序列严格检查 RNA **恰好 80 nt**，不补长、不截断、不接受 81 nt 或历史短序列。
OGA 的 OGA504×2、5VVO-only 蛋白模板和 AF3 五独立 seed 约束仍由上游输入生成器保持；本模块不改变其配置。
后置筛选默认要求每条候选有 **5 个不同 seed** 的模型记录；OGA 默认继续要求 `target_RMSD < 5 Å`。
本模块不自动执行 parent-family/序列 identity 多样性选取，也不覆盖历史 deploy 清单；这些仍是后续 wetlab 选样步骤。

## 2. 精确定义

| 参数 | 默认值 | 边界与定义 |
|---|---:|---|
| `min_helices` / `max_helices` | 2 / 4 | 合格 helix 数为 2、3 或 4 |
| `min_helix_pairs` | 3 | 连续配对 `(i,j), (i+1,j-1), …` 至少 3 对 |
| `allow_rna_wobble` | true | RNA 接受 AU、UA、GC、CG、GU、UG |
| `max_tail_5` / `max_tail_3` | 8 / 8 | 各端从末端到第一个互补配对碱基之前的连续未配对长度，8 可通过，9 不通过 |
| `contact_distance_angstrom` | 5.0 | RNA/DNA 核苷酸任一重原子距任一蛋白重原子 **≤5 Å** 为接触 |
| `max_terminal_contact_fraction` | 0.5 | 两端尾部接触核苷酸数 / 全部接触核苷酸数，要求 **严格 <0.5** |

位置索引为 1-based；每个 helix 是最大连续栈，一个 6-bp helix 不拆成两个 3-bp helix。
bulge 或 internal loop 会中断连续栈，左右分别计数；短于 3 对的栈不计入合格 helix，但仍是已配对碱基，不人为延长游离尾。
保留预测器给出的 pseudoknot 配对关系；不将交叉配对强行改写成无假结结构。
预测的非互补配对不会作为本规则中的配对，记录在 `noncomplementary_pairs_ignored`，并影响相应尾长。
这一定义筛选的是连续互补茎，并非把所有软件所称的整个 stem-loop 当作一个 helix。

设某预测器给出的两端未配对集合为 T，某复合物的蛋白接触核苷酸集合为 C：

`terminal_contact_fraction = |T ∩ C| / |C|`。

采用核苷酸计数，不是原子对数、埋藏面积或接触能量；同一核苷酸接触二聚体两条链只计一次。
无蛋白接触（C 为空）不能通过。等于 50% 不能通过。5′、3′ 尾部合并后判断，不分别放宽。
只使用 occupancy >0 的重原子，排除 H/D；水、离子、糖配体不作为蛋白残基。
链必须完整且与输入 NA 序列完全一致；缺失残基、多模型文件、相同 NA 链导致歧义会报错，不能通过局部比对隐藏缺失尾部。
多条相同 NA 链时用 `--na-chain` 明确指定；可用 `--protein-chains B C` 限制蛋白链。

最终结构条件：**存在一个预测器，其 helix、尾长、该模型中的尾部接触比例全部通过**。
不得拼接不同预测器的有利部分。缺少复合物时只有 `secondary_pass_contact_pending`，不是最终通过。
模型的接触距离只是一种几何 proxy，不能证明实验亲和力、特异性或正确 docking；自由 RNA 的预测二级结构也不必等于蛋白结合态。

## 3. 预测器与 DNA

RNA 对每个唯一序列实际运行以下三种预测器；相同序列仅复用同批预测，但保留全部候选 ID 和 parent 来源：

- [SPOT-RNA](https://github.com/jaswindersingh2/SPOT-RNA)：保留官方五模型 ensemble，读取最终 BPSEQ，不以概率矩阵自行重定义官方配对结果；方法引用 [Singh et al., 2019](https://www.nature.com/articles/s41467-019-13395-9)。
- [MXfold2](https://github.com/mxfold/mxfold2)：使用官方 TrainSetAB 权重和 `mxfold2 predict` 输出；方法将学习模型与热力学信息结合，见 [原论文](https://doi.org/10.1038/s41467-021-21194-4)。
- [ViennaRNA RNAfold](https://www.tbi.univie.ac.at/RNA/RNAfold)：实际调用命令行 RNAfold，读取 MFE dot-bracket，默认 37°C；不把 MFE 能量与不同学习模型的 score 混合比较；软件引用 [Lorenz et al., 2011](https://doi.org/10.1186/1748-7188-6-26)。

生物学判定是 OR，但工程完整性单独检查：默认三种 RNA 方法必须全部成功完成。
任一未安装、超时、非零退出、序列/长度不匹配或配对表损坏，整批记为 `incomplete`，不会静默降级为“另外一个通过即可”，也不会伪装成生物学失败。
原始 stdout、stderr、运行命令、退出码、耗时、输出 SHA256 均保留，供修复后在新的输出目录重跑。
不使用跨运行隐式缓存，避免修改阈值或更换权重后误用旧结果。

DNA 不喂给 RNA 专用深度模型，也不把 T 换成 U 后用 RNA 参数代替。
当前已实现的 DNA 后端是 **RNAfold + 显式 `dna_mathews2004.par` + `--noconv`**；只接受 AT/TA/GC/CG 为互补配对，不把 GT 当作 RNA GU wobble。
另有两种可选方法经过官方文档核对，但**本版本未安装/集成为适配器**：

- [RNAstructure Fold](https://rna.urmc.rochester.edu/Text/Fold.html)：支持 `--DNA` / `--alphabet DNA` 和 CT 输出；可作为后续独立 DNA 验证器。
- [NUPACK](https://docs.nupack.org/model/)：支持显式 DNA material 和温度/离子条件，可处理更广的核酸热力学问题；其安装和许可需用户按官方要求自行获取，本模块不代为注册或接受条款。

DNA 目前是一个方法的判定，不声称三模型共识。温度参数仅传给 RNAfold；不要把它理解为对 SPOT-RNA/MXfold2 的物理条件控制。
本筛选也不包含 RNA/DNA 的化学修饰或 G-quadruplex 建模。

## 4. 安装与资源隔离

`install.py` 新建四个隔离目录：`spotrna`、`mxfold2`、`vienna`、`runner`。
不修改用户现有 torch/TensorFlow 环境，不编辑上游预测器源码或权重。
SPOT-RNA 固定源码 commit `dfd027727b3890d2a80aee189b2a48ca27063163`；
MXfold2 参考源码 commit `51b213676708bebd664f0c40873a46e09353e1ee`；若提供官方 0.1.2 wheel，优先安装该发布版并记录 wheel SHA256，不把参考源码 commit 冒充为 wheel 的构建 commit。
依赖初始固定为 Python 3.10、SPOT-RNA TensorFlow CPU 2.15.1、MXfold2 torch 1.13.1 CPU、ViennaRNA 2.7.0。
安装的实际 lock/freeze、源码/权重归档 SHA256、Slurm job ID 保存在安装目录；请以实际验证记录为准，不以脚本存在代替安装成功。
模型只从官方项目列出的来源获取；分发时仍需遵守各上游的许可。

预先下载并放入 `SS_ARCHIVES`（不要放进 Git）：

```text
spot-source.tar.gz        https://codeload.github.com/jaswindersingh2/SPOT-RNA/tar.gz/dfd027727b3890d2a80aee189b2a48ca27063163
mxfold-source.tar.gz      https://codeload.github.com/mxfold/mxfold2/tar.gz/51b213676708bebd664f0c40873a46e09353e1ee
SPOT-RNA-models.tar.gz    https://www.dropbox.com/s/dsrcf460nbjqpxa/SPOT-RNA-models.tar.gz?dl=1
```

提供 uv、系统 Python 3.10 和 micromamba 可执行文件。安装也通过 Slurm：

```bash
export SS_CODE=/path/to/NACraft SS_PREFIX=/path/to/new/ss_filter
export SS_ARCHIVES=/path/to/archives
export SS_UV=/path/to/uv SS_MICROMAMBA=/path/to/micromamba
sbatch "$SS_CODE/NACraft/filter/slurm_install.sh"
```

离线安装可设置 `SS_WHEELHOUSE=/path/to/wheels`，该目录须包含 Python 3.10 / Linux 对应的全部依赖 wheel；安装器使用 `--no-index`，缺包即报错。
MXfold2 可将 [官方 Linux CPython 3.10 wheel](https://github.com/mxfold/mxfold2/releases/download/v0.1.2/mxfold2-0.1.2-cp310-cp310-manylinux_2_17_x86_64.whl)
按原文件名放入 `SS_ARCHIVES`；否则需要 C++17 编译器和 Python 3.10 开发头文件从源码构建。无需系统管理员安装开发包即可使用官方 wheel。
若 `SS_ARCHIVES` 中有 [官方 ViennaRNA 2.7.0 源码包](https://www.tbi.univie.ac.at/RNA/download/sourcecode/2_7_x/ViennaRNA-2.7.0.tar.gz)，
命名为 `ViennaRNA-2.7.0.tar.gz`，则在 Slurm 内从官方源码编译 RNAfold，禁用不需要的脚本绑定/附加工具和文档构建，不需要 micromamba。
否则使用 bioconda/conda-forge 安装同版本。两条路径均不编辑上游源码。

`slurm_install.sh`、`slurm_predict.sh` 默认各用 8 CPU /32 GB，不申请 GPU；不在 A800 或登录节点运行模型。
线程数必须为 1–64 且不超过 Slurm 分配。三个预测器串行处理一个批次，SPOT-RNA 权重仅按批次加载，不逐条重新加载五模型。
SPOT-RNA 会修改自己的输入 FASTA、在源码目录创建 TFRecord，因此适配器提供私有输入副本和唯一文件名；源目录须可写，用户原始输入不改。
如有多用户并行，建议每用户一个安装前缀。输出目录必须不存在，防止旧输出被误当新结果。

## 5. 使用

CSV 至少有 `candidate_id,sequence`，可附 `group,parent_id,role` 等；也接受 FASTA。
ID 不能重复，序列只接受实际 ACGU / ACGT，空白移除、大小写标准化，不静默替换 T/U。
安装后生成 `predictors.json`，修改其中的 `rules` 即可调整全部结构阈值。

```bash
# 以下计算命令放在 sbatch/srun 的计算节点中执行。
cd /path/to/NACraft
/path/to/ss_filter/runner/bin/python -m NACraft.filter predict \
  --input all_candidates.csv --config /path/to/ss_filter/predictors.json \
  --output analysis/ss_prediction_v1 --polymer-type rna --target OGA

# 只为生成的 af3_input_candidates.csv 提交后续 AF3；AF3 仍使用五独立 seed。
# AF3 已完成时，可使用原始的逐 seed 指标表直接评估，不要先取跨 seed 的列最大值。
/path/to/ss_filter/runner/bin/python -m NACraft.filter evaluate \
  --predictions analysis/ss_prediction_v1/predictions.json \
  --metrics af3_seed_metrics.csv --structure-root /path/to/batch \
  --output analysis/ss_af3_v1 --na-chain A --protein-chains B C \
  --iptm-column max_pair_iptm --min-iptm 0.0 \
  --plddt-column rna_plddt --plddt-scale 1 --min-plddt 0.5 \
  --required-seeds 5 --max-target-rmsd 5
```

`--min-iptm 0.0` 仅是接口默认下界，不等于“高 ipTM”的科学阈值；可按实验方案提高。
置信度统一为 0–1；如果原 CSV 的 pLDDT 是 0–100，必须显式给 `--plddt-scale 100`。
两项置信度阈值都是严格 `>`。`rna_plddt` 与 `complex_plddt` 是不同指标，不自动互相替代。
`max_pair_iptm` 应是同一个模型中 RNA–蛋白链 pair 的最大值，不是 OGA 两条蛋白链之间的 pair ipTM，也不是 global ipTM。
RNA–二聚体整体相互作用可另外报告两个 pair 值或其最小值；这里保留用户指定的最大 pair 排序，不将其解释为同时跨接两条蛋白链。

逐 seed 指标至少有 `candidate_id,seed,model_relpath,max_pair_iptm,rna_plddt`；OGA/启用 RMSD 阈值时还需 `target_RMSD`。
每个候选/seed 只接受一行；若每个 seed 有多个 sample，先按已声明的、可复现的规则选定该 seed 模型，不能把 sample 当作独立 seed。
已有 `model_sha256` 会核验，`sequence` 会核验。结构缺失/错误不能最终通过。
其他旧的口袋、clash、多样性等标准不在本模块重复实现，必须保留在原有后续筛选中。

### 输出与解释

- `predictions.json`：规则、配置/输入哈希、各候选的所有配对表、helix、尾长和判定，及安装 provenance。
- `secondary_summary.csv`：所有候选状态，错误不丢行。
- 预测阶段 `summary.json`：总候选数、唯一序列数、每种方法及 OR 通过数、未完成状态数。
- `af3_input_candidates.csv/.fasta`：三方法完整且至少一方法通过二级结构条件的候选；**不是最终通过名单**。
- `all_seed_decisions.csv`：所有 AF3 行的接触→置信度→RMSD→seed 完整性判定；尚无 AF3 的候选记录为 pending。
- `contact_details.json`：模型哈希、链/残基映射、接触位置及各方法的尾部接触比例。
- `ranked_candidates.csv`：每个候选取通过条件的最高 pair ipTM 模型；该行 pLDDT/RMSD/seed 都来自同一模型。
- `summary.json`：阈值、状态计数和输入哈希。

“五个 seed 完整”是有五条不同 seed 记录；某个 seed 因结构错误/不满足规则不会被选为代表。
错误行保留并使 CLI 返回非零；无可通过候选是正常科学结果，不填充名额。

## 6. 验证与论文记录

当前 4090 安装、依赖锁定、Slurm 核验和 378 条 OGA 候选整批结果见 [validation/README.md](validation/README.md)。

`verify.py` 是实现后的回归核验，不是设计优化，也不训练模型。它检查 2/4 与 1/5 个 helix、2/3 对边界、8/9 nt 尾长、GU/DNA 区别、50% 接触边界、无接触、缺失结构 pending、同预测器逻辑及解析异常。
带 `--config --candidates --output` 时进一步对真实 OGA 各组序列调用全部 RNA 后端，并运行 DNA 参数后端。

```bash
srun -c 8 --mem=32G /path/to/ss_filter/runner/bin/python \
  -m NACraft.filter.verify --config /path/to/ss_filter/predictors.json \
  --candidates all_candidates.csv --output /path/to/new/verification
```

论文 Methods 可采用以下表述，并附实际版本和结果数量：

> For each designed RNA, secondary structures were predicted independently using SPOT-RNA, MXfold2 and ViennaRNA RNAfold. A structural gate required two to four maximal contiguous complementary helices, each containing at least three base pairs, and no more than eight consecutively unpaired nucleotides at either terminus. Watson–Crick and G–U pairs were accepted for RNA. Using the selected protein–RNA complex, contacting nucleotides were defined by a heavy-atom distance of at most 5 Å to the protein. The combined terminal tails were required to constitute less than half of all contacting RNA nucleotides. A candidate satisfied this gate when at least one predictor fulfilled all criteria; predictions without a complex were kept pending for contact assessment. AF3 confidence and target-conformation thresholds were subsequently applied per model before selecting the highest passing RNA–protein pair ipTM across independent seeds.

需要在论文明确：这是预先指定的启发式筛选，不是亲和力评分；不同预测器高度相关，OR 不等于统计独立重复，也不能仅凭它宣称 docking 正确。
报告全部候选分母、每方法通过数、OR 通过数、缺失/失败数，以及加入此过滤前后的变化，避免只展示通过案例。
