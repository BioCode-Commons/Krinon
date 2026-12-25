# Krinon 重构与验证

本次整理以读段从输入到输出的路径为主线。要查某项算法的位置和修改影响，请先看[维护指南](ARCHITECTURE.zh-CN.md)。[逐文件索引](FILES.zh-CN.md)也覆盖诊断工具、测试和第三方依赖。

## 哪些地方变了

| 范围与提交 | 原来的阅读难点 | 现在从哪里看 |
| --- | --- | --- |
| 命令解析 `bf9b768` | 选项识别、跨选项校验、输入准备和运行分派交错 | [AlignmentCommand](cli/align_reads.cpp) 按执行阶段组织。同一组参数的解析和校验可分别检查。 |
| 运行准备 `4ab8807` | 单双端重复组装输入、算法和输出，单端入口还夹杂逐阶段计时 | [alignment_setup.hpp](runtime/alignment_setup.hpp) 处理共用部分。[single_profile.cpp](runtime/single_profile.cpp) 单列计时循环，合并双端的配置仍由双端入口负责。 |
| 线程调度 `370d059` | 正常提交和计时路径各自管理批次，暂存和重放的边界不清晰 | [CompletedBatch](runtime/alignment_scheduler.hpp) 绑定输出与统计，调度器按输入、发布剪接结果、重放和收尾组织。普通单端读段省去无用追踪工作。 |
| 种子与窗口 `a54447b` | 两个后端各自切分读段，不同阶段用裸数值传递提前终止原因 | [findSplits](seed_search/sa_delivery.hpp) 统一切分，原有标记值在 [stage.hpp](common/stage.hpp) 中具名。 |
| Krinon 拼接 `c0591a0` | 图构造、小窗口路径、搜索与容量限制在同一大段控制流中 | [GraphWorkspace::solve](stitching/krinon_stitch.cpp) 展示分支次序。`WindowCapacity` 集中判断跳过路径是否会改变后续窗口可用的容量。 |
| 主比对 `d475668` | 并列时的候选重排和主比对标记混在一起 | [star_select.cpp](selection/star_select.cpp) 分开表达两项规则。[独立测试](tests/selection/primary.cpp) 固定候选次序、主比对和随机数消耗。 |
| 并行输入 `52efe84` | 多文件共同进度、缓冲区复用与文件组切换交错 | [ParallelFastqSource](reads/fastq.cpp) 分开判断可读范围、持有并复制记录、推进文件组。 |
| 定量 `4c6d1bb` | 分散的线程状态使条形码解析、分区计数和矩阵写出难以跟踪 | [processor.cpp](solo/processor.cpp) 按工作线程归集观察值，明确三个步骤。[quant_sink.cpp](runtime/quant_sink.cpp) 集中选择外显子和基因跨度索引。 |
| STAR 兼容拼接 `f57b51d` | 两个入口重复维护同一算法，递归搜索混有末端处理和候选保留规则 | [star_stitch.cpp](stitching/star_stitch.cpp) 共用实现，保留原有工厂接口。[stitch_window.cpp](stitching/stitch_window.cpp) 分开处理递归和候选去留。删除只写不读的包含标记及空操作。 |
| 构建与测试 `8a4dd89`、`b598b9c` | 构建依赖和工具分散，测试反复判断同一开关 | [根构建文件](CMakeLists.txt) 按模块组织依赖。[工具](tools/CMakeLists.txt)和[测试](tests/CMakeLists.txt)独立登记目标，统一由 `BUILD_TESTING` 控制测试。命令行选项用前置声明和运行时配置维持模块边界。 |

## 对照范围

基线为 `052e16f` 加开始时工作区已有的八个文件的修改，其中包括单端紧凑索引的加载方式。对照版本为 `f57b51d` 加同一份工作区修改。整理构建文件和修正头文件依赖后，`b598b9c` 加相同工作区修改生成的程序与实测文件逐字节一致。两边使用独立源码目录和 Release 构建。未提交的修改保留在工作区，未并入本次提交。因此仅检出两个提交无法精确复现这组内存和耗时数据。

测试机使用 AMD EPYC 9634、188 GiB 内存和本地 NVMe，编译器为 GCC 15.2.0，CMake 4.2.3，Ninja，Release 默认优化，未开启 IPO。读取 SRR21781765 的未压缩 FASTQ 子集，复用 GRCh38 主组装、GENCODE v50 注释和 `sjdbOverhang=150` 的同一份索引。单端读取 R1，双端同时读取 R1、R2。每次使用 32 个线程，输出完整 SAM，含未比对记录。

## 编译和测试

- 基线通过 50/50 项 CTest。每个实现阶段都重新编译并运行相关测试。新增主比对测试，同时扩展错误参数、跨文件组剪切和读取上限、计时一致性、种子区间与容量边界检查。
- 最终工作区通过 51/51 项 CTest。模块检查覆盖 198 个独立编译的头文件和 370 个源码及头文件，检查依赖方向与单双端隔离。关闭 `BUILD_TESTING` 的全新构建也通过，注册测试数为 0，主程序与启用测试时相同。README 的示例实际输出一条 `no-map` 记录，标志位为 4。
- 从 `b598b9c` 的 Git 归档全新构建，启用外部 STAR 2.7.11b 的三个额外索引对照后通过 54/54 项 CTest。使用仓库中的 `star_rank_probe.fa` 和 `star_rank_probe.gtf`，覆盖有注释、无注释及后缀排序边界。另对工作区运行 [star_cli.py](tests/integration/star_cli.py) 的外部 STAR 分支，单端、双端和重叠合并小样例通过。

## 正确性

默认配置下，两版都实际选中了 Krinon 种子、窗口和拼接算法。单端同时启用了紧凑索引、锚点优化和结果缓存。另用显式参数将三阶段都切换到内置 STAR 兼容实现。下表比较同一配置下的两个 Krinon 版本。三轮运行重复使用同一批数据。

| 配置 | 每轮输入片段 | 每版每轮 SAM 记录 | 对照轮数 | 有差异的片段 |
| --- | ---: | ---: | ---: | ---: |
| Krinon 单端 | 10,000,000 | 10,613,109 | 3 | 0 |
| Krinon 双端 | 10,000,000 | 20,802,006 | 3 | 0 |
| STAR 兼容单端 | 1,000,000 | 1,408,974 | 1 | 0 |
| STAR 兼容双端 | 1,000,000 | 2,540,912 | 1 | 0 |

使用[仓库比较器](tools/benchmark/compare_sam_fragments.cpp)的片段索引，在独立测试目录关闭组内排序和标签规范化。按 SRR21781765 片段序号逐组比较全部 SAM 记录，保留重复记录、组内先后顺序和标签顺序。只忽略不同片段间由并行写入产生的顺序差异。实际比较的组数与输入片段数逐轮一致。将头部中的程序路径和输出前缀统一后，头部也相同。`SJ.out.tab` 逐字节一致，`Log.final.out` 去掉开头四行时间与速度信息后逐字节一致。

### 只使用已提交源码

为单独验证可检出的版本，另从 `052e16f` 和 `b598b9c` 各自的 Git 归档构建，不包含工作区中的紧凑索引修改。使用相同的索引、默认 Krinon 后端和百万片段输入，各跑一轮。按上面的方法核对头部、SAM 正文、剪接表和非计时统计，结果全部一致。

| 输入 | 每版 SAM 记录 | 差异片段 | 总时间，秒 | 比对时间，秒 | 峰值 RSS，GiB |
| --- | ---: | ---: | ---: | ---: | ---: |
| 单端 100 万条 | 1,408,974 | 0 | 14.56 → 14.58 | 3.7288 → 3.7149 | 52.375 → 52.372 |
| 双端 100 万对 | 2,540,914 | 0 | 14.92 → 15.02 | 4.2215 → 4.2271 | 51.649 → 51.654 |

不同后端的结果不保证相同。例如百万双端样本中，默认 Krinon 路径比内置 STAR 兼容路径多两条记录。这一差别在基线中已经存在。上述零差异均指固定后端后的新旧版本对照。

## 工作区版本的运行时间与内存

用 `/usr/bin/time` 记录进程总时间和最大常驻内存。`--profile-runtime` 的 `mapping_wall_seconds` 从运行准备完成后开始计时，包含读写和收尾。总时间还包含参考加载、索引加载和算法绑定。索引构建及比较结果所需的时间均未计入。

| 配置 | 总时间，秒，基线 → 新版 | 比对时间，秒，基线 → 新版 | 峰值 RSS，GiB，基线 → 新版 |
| --- | ---: | ---: | ---: |
| Krinon 单端，三轮中位数 | 33.44 → 33.46 | 10.4085 → 10.4527 | 45.663 → 45.672 |
| Krinon 双端，三轮中位数 | 31.41 → 26.13 | 16.7463 → 15.4883 | 51.660 → 51.661 |
| STAR 兼容单端，单轮 | 11.36 → 11.47 | 3.0156 → 3.0133 | 29.255 → 29.260 |
| STAR 兼容双端，单轮 | 13.48 → 13.50 | 5.1863 → 5.1638 | 29.213 → 29.216 |

默认路径先预热，再依次按基线先跑、新版先跑、基线先跑的顺序交替测量。各轮的总时间和比对时间如下，单位均为秒。

| 模式 | 总时间，按轮次 | 比对时间，按轮次 |
| --- | --- | --- |
| 单端基线 | 33.43 / 33.44 / 33.46 | 10.4085 / 10.4117 / 10.4030 |
| 单端新版 | 33.45 / 33.46 / 33.62 | 10.4527 / 10.3950 / 10.4632 |
| 双端基线 | 26.08 / 31.52 / 31.41 | 15.4760 / 20.8466 / 16.7463 |
| 双端新版 | 26.13 / 26.08 / 29.41 | 15.4883 / 15.4770 / 16.9055 |

单端比对中位数增加约 0.42%，总时间增加 0.02 秒。双端基线第二轮出现明显 I/O 等待，第三轮还有初始化时间变化。保留所有轮次，不据此推断双端有稳定加速。

为减少写盘影响，双端另跑三轮，使用 `--outStd SAM` 将输出重定向至 `/dev/null`，仍生成 SAM 记录。基线比对时间为 15.5397 / 15.5553 / 15.5684 秒，新版为 15.6214 / 15.6435 / 15.6218 秒。中位数从 15.5553 变为 15.6218 秒，增加约 0.43%。总时间中位数为 26.34 → 26.47 秒，峰值 RSS 为 51.731 → 51.733 GiB。六次的记录数、剪接表和非计时统计都与写盘运行一致。该诊断改变了输出路径，SAM 内容的逐条检查以写盘组为准。

这些样本中没有观察到明显的时间或内存回退。测量在一台共享主机上完成，未固定 CPU 或清空页缓存。每种输入规模与配置的测量轮数有限，不能把小幅差异推广到其他硬件、压缩输入、BAM 排序、单细胞数据及所有选项组合。本次未重跑 [README](README.md) 中 535,736,296 条单端读段的历史全量测试。

## 怎样复查

普通构建和全量 CTest 命令见 [README](README.md)。要复查额外的三个索引测试，在配置 CMake 时设置以下三个参数，路径使用绝对路径。`KRINON_STAR_BASELINE` 指向可执行的 STAR 2.7.11b，`KRINON_STAR_DIFF_FASTA` 和 `KRINON_STAR_DIFF_GTF` 分别指向仓库 `tests/fixtures/` 中的 `star_rank_probe.fa` 与 `star_rank_probe.gtf`。额外的命令行对照可以用 `python3 tests/integration/star_cli.py build/krinon-refactored "$STAR"` 执行。

用两个独立构建目录中的可执行文件设置 `BEFORE` 和 `AFTER`，`INDEX` 指向含搜索扩展的 Krinon 索引。将 `R1`、`R2` 设为成对的 FASTQ 子集。以下 Bash 示例做一轮双端对照。单端时从 `--readFilesIn` 后去掉 `"$R2"`。如需复查内置兼容路径，在命令中加上 `--seed-backend star --window-backend star --stitch-backend star`。

```bash
set -euo pipefail
OUT=$(mktemp -d)
for version in before after; do
  binary=$BEFORE
  if [[ $version == after ]]; then binary=$AFTER; fi
  env -i PATH=/usr/bin:/bin LC_ALL=C TZ=UTC \
    /usr/bin/time -f '%e %M' -o "$OUT/$version.time" \
    "$binary" --genomeDir "$INDEX" --readFilesIn "$R1" "$R2" \
    --runThreadN 32 --outFileNamePrefix "$OUT/$version." \
    --outSAMunmapped Within --profile-runtime \
    > "$OUT/$version.stdout" 2> "$OUT/$version.stderr"
done
```

对于这个样本，每个片段的 QNAME 唯一，同一对读段共享 QNAME。可用 GNU sort 的稳定排序独立复查 SAM 正文，保留相同 QNAME 内的记录次序。需要为排序临时文件和两份正文留出额外空间。以下命令另核对剪接表和统计。SAM 头部可单独提取，检查程序路径和输出前缀以外的字段。

```bash
set -euo pipefail
export LC_ALL=C
for version in before after; do
  grep -v '^@' "$OUT/$version.Aligned.out.sam" |
    sort -s -t $'\t' -k1,1 -T "$OUT" > "$OUT/$version.by-name"
  tail -n +5 "$OUT/$version.Log.final.out" > "$OUT/$version.stats"
done
cmp "$OUT/before.by-name" "$OUT/after.by-name"
cmp "$OUT/before.SJ.out.tab" "$OUT/after.SJ.out.tab"
cmp "$OUT/before.stats" "$OUT/after.stats"
```

## 仍需注意的设计取舍

- **搜索和拼接仍有较长的函数**。[后缀搜索](seed_search/krinon_search.cpp)的预取、短前缀复用及[图搜索](stitching/krinon_stitch.cpp)的路径缓存依赖访问顺序和内存布局。保留连续循环，修改时用命中等价测试和穷举小窗口检查结果。
- **工作区与后端必须配套**。`StageWorkspace` 带有身份信息，但热路径不会逐次验证类型。运行时负责成对构造与复用。更换算法、参考或布局后要重新建立工作区，混用可能导致错误的类型转换。
- **计时和追踪保留专用分支**。逐阶段计时需要拿到中间结果。正常路径可以跳过不需要的候选计算。加入新过滤条件时要同时检查两条路径的输出。
- **兼容接口仍占用部分目录**。通用规划器和旧运行器尚未接入命令行。为保留已有库接口和链接测试，暂时保留这些声明及返回不可用的实现。`MappingBackendOptions::singleEndDefaults` 的名称也沿用旧接口，当前单双端都使用该函数。
- **部分配置和兼容分支有意保留**。单双端选项的字段相似，但重叠合并和逐阶段计时适用的布局不同。合并公开类型可能影响调用方。`KRINON_KEEP_*` 等编译分支可用于算法对照，默认构建没有覆盖所有组合。
