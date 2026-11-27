# SACH-Ex：动态异构信息网络中的显著社区搜索与索引维护

[English](README.md) | 简体中文

SACH-Ex 是 SACH 扩展论文的 C++17 实现。给定一条元路径、一个查询顶点和参数 `k`，算法在该元路径的投影图中寻找最高的显著性阈值，使查询顶点仍属于 `k`-核，并返回它在该核中的连通分量。例如，在“作者—论文—作者”投影中，两位合作发表过论文的作者相邻；`k = 3` 要求社区中的每位作者在社区内至少有三位合作者。程序支持在线搜索和索引查询，也支持在网络结构或顶点显著性发生变化时按批次更新索引。

复现论文图表可以直接从[仓库中的实验结果](#从已有结果生成论文图表)开始。要在自己的网络上运行查询或维护索引，先编译程序，再按下文准备数据。

## 编译和测试

在仓库根目录使用 GNU Make 和 g++ 9 或更高版本。正确性测试会自行生成小型随机网络，无需下载数据集。

```bash
make
make test
```

`make` 生成实验程序 `bin/sach_exp`、合成数据生成器 `bin/gen_synth`、格式转换器 `bin/convert_hinjava` 和测试程序 `tests/test_main`。`make test` 执行 `./tests/test_main 100 4`，全部通过时输出 `ALL TESTS PASSED`。静态测试将索引查询结果与穷举结果逐项比较。动态测试在每批随机更新后重建索引，并核对显著性数、核数、森林节点数和查询结果。

## 算法与源码

| 功能 | 实现 | 源码 |
|---|---|---|
| 在线搜索 | Basic 是基础算法。HSCQ 在因子化表示上进行局部搜索并支持提前终止，HSCAQ 进一步复用连通分量和核。 | [online.h](src/online.h) |
| HSCI 索引 | 用并查集根据各层的 `k`-显著性数构建合并森林。代码也保留了会议版的递归剥离构建算法，供实验比较。 | [index.h](src/index.h) |
| HSCCI 索引 | 对各顶点的显著性数序列进行游程编码，并使用因子化投影。 | [index.h](src/index.h)、[hin.h](src/hin.h) |
| 投影、核分解与显著性计算 | 加载异构网络、解析元路径，构建因子化投影与投影图；通过桶剥离完成核分解，通过剥离计算各层的显著性数。 | [hin.h](src/hin.h)、[core.h](src/core.h)、[sigma.h](src/sigma.h) |
| 公共组件与正确性测试 | 计时器、集合和并查集等基础组件，以及用于测试的穷举实现。 | [common.h](src/common.h)、[brute.h](src/brute.h)、[test_main.cpp](tests/test_main.cpp) |

HSCI 和 HSCCI 都支持精确维护，更新类型包括插入或删除边、插入或删除顶点，以及修改顶点显著性。程序先更新受影响的投影和核，再通过 DownProp 和 UpRegion 更新显著性数。修复合并森林时，程序按层限定受影响区域，并利用路径合并、连通性证书和原位迁移减少重建工作。

维护算法也可切换到重算。每层的显著性更新阶段以扫描该层约一半的工作量为预算。当一批更新至少包含 100 次操作，且改变的显著性数超过总数的 2% 时，程序可整体重算显著性数和森林。对于大批次，如果根据此前大批次预测的维护成本已超过重算成本，可以直接重算。相关参数为 `large_min`、`bulk_ratio` 和 `adaptive_batch`。见 [index.h](src/index.h)。

## 数据准备

每个数据集使用一个目录，包含以下四个文本文件。元路径用类型代码表示，例如 `A-P-A` 表示“作者—论文—作者”。

| 文件 | 每行格式 | 说明 |
|---|---|---|
| `types.txt` | `<type_id> <type_code>` | 类型编号为 0 到 T−1 |
| `nodes.txt` | `<node_id> <type_id>` | 顶点编号为 0 到 n−1 |
| `edges.txt` | `<u> <v>` | 一条无向边的两个端点 |
| `weights.txt` | `<node_id> <significance>` | 顶点的显著性值 |

**公开异构网络。** 论文使用 Douban Movie、Douban Book、Yelp、LastFM、AMiner、DBLP-S、Amazon 和 MovieLens。原始数据需从上游仓库获取，论文使用的提交为 `cc05c48`。以下命令在仓库根目录运行。转换器按顶点类型从数据中提取显著性值，例如平均评分、播放次数或发文量；输出的 `meta.json` 和 `idmap.txt` 分别记录元数据和编号映射。见 [转换脚本](tools/convert_public.py)。

```bash
git clone https://github.com/librahu/HIN-Datasets-for-Recommendation-and-Network-Embedding public-hin
git -C public-hin checkout cc05c48
export RAW="$PWD/public-hin" DATA="$PWD/data" OUT="$PWD/results"
python3 -I tools/convert_public.py "$RAW" "$DATA"
```

**会议版数据。** 对包含 `vertex.txt` 和 `graph.txt` 的 HIN-JAVA 数据，运行 `bin/convert_hinjava <in_dir> <out_dir> <codes> deg`。`deg` 以顶点的度作为显著性；如需使用原始 `weight.txt`，将最后一个参数改为 `orig`。各数据集的类型代码和实验目录如下。

| 数据集 | 类型代码 | 实验目录名 |
|---|---|---|
| IMDB | `M,A,D,W` | `imdb` |
| DBLP | `P,A,V,T` | `dblp_full` |
| Foursquare | `R,U,V,C` | `foursquare` |
| PubMed | `G,D,C,S` | `pubmed` |

**合成数据。** `bin/gen_synth <out_dir> <num_papers> [seed]` 按指定的论文数生成包含作者、论文、发表场所和术语的异构网络。见 [合成数据生成器](tools/gen_synth.cpp)。

## 运行实验

准备好数据后，可以先运行单项查询或维护实验。以下示例沿用上节的 `DATA` 环境变量。第一条命令在豆瓣电影网络上测试五个 `k` 值，第二条命令在 AMiner 上执行 20 批混合更新，每批 10 次，并在更新流结束后与重建结果核对。

```bash
bin/sach_exp "$DATA/douban_movie" query --mp A-M-D-M-A \
  --ks 4,8,16,32,64 --nq 100 --nq_online 10 --budget 30

bin/sach_exp "$DATA/aminer" maint --mp A-P-A --ops mix --batch 10 --nb 20 \
  --kcap 64 --modes inc,hscci,comp,rebuild,rebuild_c --verify
```

`--ops` 可选 `ins`、`del`（插边、删边），`vins`、`vdel`（插点、删点），`wgt`（修改显著性），`mix`（混合以上五类操作）或 `smix`（仅混合边与顶点的增删）。

`--modes` 中，`inc` 和 `hscci` 分别维护 HSCI 和 HSCCI，`comp` 重算受影响的 `k`-核连通分量，`rebuild` 和 `rebuild_c` 分别从头重建两种索引。消融实验还可使用 `nocert`（关闭森林修复的快速路径）、`inc_full`（将受影响标记扩展到祖先节点）和 `tree`（重建每棵受影响的树）。启用 `--verify` 后，可在标准错误输出中查看差异数，`mismatches=0` 表示本次核对没有发现差异。完整命令见 [实验驱动程序](tools/sach_exp.cpp)。

要运行主要实验脚本，执行 `bash scripts/run_all.sh`。也可按下表选择单项脚本。实验结果按名称追加到 `$OUT/*.csv`，对应日志写入 `$OUT/*.log`，总体进度见 `$OUT/run.log`。

| 脚本 | 实验内容 |
|---|---|
| [run_census.sh](scripts/run_census.sh) | 枚举半路径长度不超过两跳的元路径 |
| [run_static.sh](scripts/run_static.sh) | 数据集统计、索引构建时间与大小，以及递归剥离基线 |
| [run_build64.sh](scripts/run_build64.sh) | 测量 `K = 64` 时的索引构建时间与大小 |
| [run_query.sh](scripts/run_query.sh) | 查询效率与效果 |
| [run_maint.sh](scripts/run_maint.sh) | 比较不同更新类型、批大小和索引维护方法 |
| [run_ablation.sh](scripts/run_ablation.sh) | 森林修复策略的消融实验 |
| [run_dist.sh](scripts/run_dist.sh) | 比较真实、独立、正相关和负相关的显著性分布 |
| [run_scale.sh](scripts/run_scale.sh) | 合成网络上的可扩展性；最大规模约 1,200 万篇论文、8,800 万条边，所需内存超过 10 GB |
| [run_extra.sh](scripts/run_extra.sh) | 更新流中的社区变化与 AMiner 案例分析 |

查询脚本的 `BUDGET` 默认是每个在线算法、每个 `k` 值 10 秒，`NQ_ONLINE` 默认是 10。对于 DBLP 大图（`dblp_full`）和 Foursquare，`NQ_BIG` 默认是 10，`KS_BIG` 默认是 `8,32`。分布与规模实验仅在 `QUERY=1` 时测量查询时间。规模实验还可以用 `SIZES` 指定论文数、用 `BATCHES` 指定批大小，并用 `APAPA_MAX` 限定运行 `A-P-A-P-A` 的最大数据规模。

维护脚本默认对 `FULL_PAIRS` 中的两个“数据集—元路径”组合遍历全部更新类型和批大小。其他常规组合在批大小为 1 时测试各更新类型，在每种批大小下测试混合更新。`FULL=1` 会将完整网格扩展到其他常规组合；`dblp_full` 和 `foursquare` 始终只运行混合更新。脚本会跳过对应 CSV 中已完成的配置，支持中断后继续。也可按数据集拆分任务，各自写入单独的 CSV 后再合并。

```bash
ONLY="foursquare" MAINT_CSV=maint_s1 bash scripts/run_maint.sh
python3 -I scripts/merge_csv.py "$OUT/maint_merged.csv" "$OUT"/maint_s*.csv
```

创建 `$OUT/HOLD` 可让使用公共运行函数的脚本在两次运行之间暂停，移除该文件后继续。脚本的公共设置见 [env.sh](scripts/env.sh)。

## 从已有结果生成论文图表

如果只需查看或绘制论文结果，可直接使用仓库内的 [results_m](results_m/)。其中大部分 CSV 按配置汇总，数值列是可用随机种子的均值，`n_seeds` 记录参与汇总的种子数；`maint_raw.csv` 和 `dyn.csv` 保留逐次运行记录。汇总脚本使用种子 7、8、9 的服务器运行结果，可扩展性数据来自更早的一次同设置实验。完整的原始运行目录需另行准备。见 [aggregate_m.py](scripts/aggregate_m.py)。

以下命令在仓库根目录运行，需要 Python 3、NumPy、pandas 和 Matplotlib。第一次运行时使用新的输出目录，便于核对生成的文件。

```bash
# 正文表 2–4、图 2–3，以及补充表 S3–S8、图 S2–S3
python3 -I scripts/plots.py results_m paper-output

# 补充表 S9–S15，并将这部分分析的统计数值输出到终端
python3 -I scripts/plots_m_extra.py results_m paper-output

# 输出实验部分引用的统计数值
python3 -I scripts/numbers_m.py results_m
```

第一条命令生成 `paper-output/figures/` 下的四张 PDF 和 `paper-output/tables/` 下的 LaTeX 表格。正文查询图 `query.pdf` 展示六组“数据集—元路径”组合，补充查询图 `query_full.pdf` 展示全部十二组；`maint.pdf` 和 `scale.pdf` 分别展示索引维护和可扩展性结果。脚本检测到 `pdflatex` 时会使用 PGF 和 `mathpazo` 排版，否则使用 Matplotlib 的 PDF 后端。采用 PDF 后端时，脚本会保留输出目录中已有的 `query_full.pdf`。见 [plots.py](scripts/plots.py)。

第二条命令将外部基线、更新流回放、参数敏感性、相关性和延迟等补充表写入同一个 `tables/` 目录。如果单独运行这一步，请先执行 `mkdir -p paper-output/tables`。已有的补充统计输出见 [numbers_extra_m.txt](numbers_extra_m.txt)，第三条命令对应的正文统计见 [numbers_m.txt](numbers_m.txt)。若要汇总自己新运行的实验，可用 `python3 -I scripts/summarize.py "$OUT"`。

## 服务器复现环境

论文实验在配备两颗 AMD EPYC 7542 和 64 GB 内存的服务器上运行，系统为 Ubuntu 22.04，编译器为 g++ 11.4。各次运行均为单线程，最多同时运行两个实验；每个实验通过 `taskset` 绑定到独立物理核，两个核位于同一 NUMA 节点的不同核心复合体。环境记录见 [ENV.txt](results_m/ENV.txt)。

在线查询使用 `--budget`，递归剥离构建使用 `--peel_budget`。程序在算法步骤之间检查预算，因此实际用时可能略超设定值。`build.csv` 中的负耗时表示该次构建未在预算内完成。论文的服务器维护实验对每种配置下的每个方法采用一小时时限；若单独运行仓库中的 `run_maint.sh`，需自行设置这一时限。

## 外部基线

[bench_dynics.cpp](tools/bench_dynics.cpp) 在元路径投影图上运行 DynamicICS 代码库提供的 ICD-order 和 ICP-Index 维护算法。比较这两种方法时，需要另行获取 DynamicICS 源码。获取方法、构建步骤和适配说明见 [DynamicICS 基线说明](third_party/README_DynamicICS.md)。

## 许可证与引用

SACH-Ex 软件及其随附文档采用 [MIT 许可证](LICENSE)。

Y. Liu, F. Guo, Y. Guo, Y. Zhao, H. Shen, and X. Cheng. *Significant Community Search and Index Maintenance in Dynamic Heterogeneous Information Networks*. 本文是 ICDE 2024 论文 *SACH: Significant-Attributed Community Search in Heterogeneous Information Networks* 的扩展版。
