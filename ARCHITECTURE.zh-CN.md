# Krinon 维护指南

Krinon 是一个用 C++20 编写的 RNA 比对程序。最便捷的阅读起点是先跟踪一条普通单端读段，再看双端重叠、剪接过滤和其他可选分支。[文件索引](FILES.zh-CN.md)列出目录内每个文件的职责，[验证报告](VALIDATION.zh-CN.md)记录本次改动的测试范围。

## 先读哪几个函数

| 要回答的问题 | 入口 | 读到这里应当知道什么 |
| --- | --- | --- |
| 这条命令会做什么 | [main 与 dispatch](cli/main.cpp) → [AlignmentCommand::execute](cli/align_reads.cpp) | 参数来自哪里，输入有几端，是否需要启动比对 |
| 哪些对象会跨读段复用 | [runSingleSam](runtime/single_alignment.cpp) 或 [runPairedSam](runtime/paired_alignment.cpp) | 哪些算法绑定到同一参考，哪些运行选项会改变绑定 |
| 各线程怎样分工 | [runParallelAlignment](runtime/alignment_scheduler.cpp) | 谁领取批次、提交结果、重放读段，出错时谁负责取消 |
| 一个片段怎样得到候选 | [单端 mapSingle](pipeline/single_end/mapping_composition.cpp) 或 [双端 mapPair](pipeline/paired_end/mapping_composition.cpp) | 怎样从种子到窗口再到候选，何时提前结束 |
| 哪些候选写入结果 | [单端 run 与 finalizeEffects](pipeline/single_end/pipeline.cpp) 或 [双端 runPair 与 finalizeEffects](pipeline/paired_end/pipeline.cpp) | 怎样选择主比对、过滤、生成剪接观察值、投影和统计 |
| 最后怎样落盘 | [IOutputSink](output/sink.hpp) 与 [finishConcurrentAlignment](runtime/alignment_scheduler.cpp) | 哪些数据逐批写出，哪些必须等所有线程结束才汇总 |

命令行实际调用的是上述两个 `run*Sam` 入口。`runtime/planner.cpp`、`single_runner.cpp` 和 `paired_runner.cpp` 保留了早期库接口，调用会返回组件不可用。不要从这三处追踪命令行运行过程。

## 目录和依赖方向

| 目录 | 职责和依赖方向 |
| --- | --- |
| `cli/`、`runtime/` | 命令行把文本转换为运行选项。运行时绑定具体后端、参考、工作线程和输出。参数解析通过运行时使用底层配置。 |
| `common/`、`profiling/` | 提供跨模块的值类型、失败信息、工作区约定和可选的进度报告。 |
| `annotation/`、`reference/`、`index/`、`third_party/` | 把注释和参考序列转换为能搜索的索引。第三方后缀排序库由索引模块封装。 |
| `reads/`、`bam/` | 从文件或流还原读段。BAM 读取与独立的 BAM 后处理共用目录，读段源只依赖其中的读取接口。 |
| `pipeline/single_end/`、`pipeline/paired_end/` | 按片段组合各算法，负责提前结束、重叠合并、缓存及投影。双端合并复用单端的候选生成。 |
| `seed_search/`、`window/`、`stitching/`、`selection/` | 每个模块定义本阶段的输入、结果及算法接口。窗口算法依赖种子命中访问接口，无需知道后缀数组布局。 |
| `chimeric/`、`sam/`、`splice_junction/`、`statistics/` | 处理嵌合、生成报告记录、收集剪接证据和统计增量。 |
| `quantification/`、`solo/`、`output/` | 定量和单细胞分析消费投影结果，输出模块负责序列化、压缩、排序和写出。 |
| `tests/`、`tools/` | 检查行为、依赖与算法等价性，提供离线构建、逐阶段追踪和结果比较程序。 |

[模块检查](tests/architecture/check_architecture.py)定义允许的头文件依赖，并独立编译各模块头文件。修改公共类型后应执行 `ctest --test-dir build -R module_headers_and_boundaries --output-on-failure`。

## 一次运行的生命周期

### 1. 分派命令和建立参考

[Parameters](cli/parameters.cpp) 持有展开后的参数字符串，处理参数文件和命令行覆盖。位置参数形式的 `alignSingleSam`、`alignPairedSam` 保留自己的解析器。常用的 STAR 风格命令进入 [AlignmentCommand](cli/align_reads.cpp)。输入选项先解析文件清单、SAM/BAM 布局、条形码和剪切设置，去掉独立的条形码输入后才确定是单端还是双端。逗号分隔的文件按相同位置配成输入组。

新参考由 [runGenomeGenerate](cli/genome_generate.cpp) 创建。[GenomeReferenceService](runtime/reference_service.cpp) 组织 FASTA、染色体边界、注释及合成剪接序列。GTF 的解析、剪接候选规范化和表格写出分别在 [gtf_loader.cpp](annotation/gtf_loader.cpp)、[junction_database.cpp](annotation/junction_database.cpp) 和 [table_writer.cpp](annotation/table_writer.cpp)。[SuffixArrayIndexBackend::build](index/suffix_array_index.cpp) 构造后缀排序和前缀查找表，写入后重新加载核对。主要产物是 `reference.bin`、`index.sa` 和注释表。

基础索引可直接比对。若需 Krinon 搜索扩展，可用 [krinon-build-search-extension](tools/build_search_extension.cpp) 生成 `krinon-search.ext`。比较其他搜索表布局时，使用 [krinon-build-seed-index](tools/build_seed_index.cpp) 和新的输出目录。新目录中未变的文件可能以符号链接指向原目录，原目录需要保留。

独立的 `liftOver`、`soloCellFiltering`、`inputAlignmentsFromBAM`、索引升级和缓存管理命令各有分派路径。它们不需要进入逐片段比对循环。

### 2. 绑定算法和输出

单端和双端都通过 [mapping_backends.cpp](runtime/mapping_backends.cpp) 选择种子、窗口和拼接实现。没有显式指定后端时，存在搜索扩展的索引默认选择三项 Krinon 实现，否则选择三项 STAR 兼容实现。只显式设置一项时，其他两项默认使用 STAR。做单变量实验时应同时写明三个后端，并检查标准错误流中的 `mapping_backends`。程序内部的 `star` 是兼容实现，外部 STAR 可执行文件只用于可选对照。

运行时插入序列或剪接位点会改变后缀排序。单端改用 STAR 种子搜索，双端 Krinon 路径可用 [JunctionSearchTables](index/junction_search.cpp) 重建查询表。保留其他后端选择。构建时的兼容开关也可能指定回退路径。

[alignment_setup.hpp](runtime/alignment_setup.hpp) 统一准备种子搜索约定、嵌合检测器、投影配置、输入源和输出对象。搜索用的参考与报告坐标用的参考可能不同。[ReportingReference](runtime/reporting_reference.hpp) 在需要时持有原始基因组，供 SAM 头、坐标投影、剪接表和定量共享。

### 3. 读取、调度和逐片段比对

```text
IReadSource → ReadBatch → RawFragment
    → prepareSingleFastq / preparePairedFastq → MappingRead
    → ISeedFinder → SeedBatch → IWindowBuilder → WindowBatch
    → ISingleStitcher / IPairedStitcher → CandidateSet
    → select → SelectionResult → filterRead → FilterDecision
    → finalizeEffects → FragmentEffects
    → IOutputSink::append → OutputBatch → submit
    → finishConcurrentAlignment → IOutputSink::finish
```

[reads/fastq.cpp](reads/fastq.cpp) 对普通 FASTQ 分块预读。多个线程帮助补齐各文件共有的完整记录前缀，领取批次后持有缓冲块，直至记录复制完毕。压缩文件、命令流和 FASTA 另见 [stream.cpp](reads/stream.cpp) 与 [parallel_stream.cpp](reads/parallel_stream.cpp)。SAM/BAM 输入先经 [alignment_input.cpp](reads/alignment_input.cpp) 恢复读段。调度器只在输入源或输出端不支持并发时串行化相应操作。

1. **准备**。[fastq_prepare.cpp](reads/fastq_prepare.cpp) 应用剪切和质量设置，建立正向、互补及反向互补编码。双端组合顺序为第一端、一个分隔符、第二端的反向互补序列。
2. **找种子**。[findSplits](seed_search/sa_delivery.hpp) 按非 A/C/G/T 碱基切分，保留满足长度和数量限制的区间。后端在后缀数组上查找最长精确匹配。[sa_delivery.cpp](seed_search/sa_delivery.cpp) 提供命中位置访问，合成剪接序列上的命中可投影为多个基因组块。
3. **建窗**。先用符合重复次数限制的锚点建立同链窗口，合并或扩展边界，再按窗口归属分配种子。Krinon 可复用已访问的锚点区间和缓冲区。提前停止通过 [StageMarkers](common/stage.hpp) 向后传递，仍需生成正常的未比对结果和统计。
4. **拼接**。STAR 兼容路径按纳入和跳过种子的顺序递归。Krinon 优先直接枚举可控的小窗口，必要时建立可连接种子的图，按种子顺序扩展路径。边是否可复用取决于当前末端长度及错配预算。剪枝必须同时保证得分上界足够低、释放的槽位不会改变后续窗口是否被访问。相同得分下的顺序也影响主比对。
5. **选择与投影**。[star_select.cpp](selection/star_select.cpp) 先保留得分范围内的候选，再处理多重命中上限、并列和主比对。超过上限时保留候选数量，交给过滤函数确定拒绝原因。输出数量上限与多重命中过滤是两个不同条件。需要恢复坐标时，在收集剪接观察值前先做投影。SAM 投影、可选嵌合检测及统计组成当前片段的结果。

单端还可能使用 [anchor_pair.cpp](pipeline/single_end/anchor_pair.cpp) 的得分界限或 [selection_memo.hpp](pipeline/single_end/selection_memo.hpp) 的确定性结果缓存。缓存命中后仍为当前读名、质量值和统计生成结果。双端使用线程私有的上一条序列缓存。开启双端重叠时，[star_overlap.cpp](pipeline/paired_end/star_overlap.cpp) 尝试合并、按单端比对、再投影回两端并重新计分。正常路径可推迟原双端比对，追踪路径还要保留原双端得分。

### 4. 重试、汇总和写出

- `--twopassMode Basic` 由 [runTwoPass](runtime/two_pass.hpp) 启动两次运行。第一遍写出发现的位点，释放工作区和索引后，第二遍将位点插入参考并重新比对。
- `--outFilterType BySJout` 保持当前索引。首次比对收集全部位点证据，[DeferredReads](runtime/deferred_reads.cpp) 暂存需要重试的原始读段。线程会合后发布接受的内含子区间，再由各线程重放自己的暂存文件。
- WASP 在 [withVariants](runtime/variant_mapping.cpp) 中重新比对替代等位基因，必要时使用去掉重叠或嵌合检测的独立流水线。辅助工作区按需创建。
- [QuantSink](runtime/quant_sink.cpp) 在输出截断前接收比对，用于基因、转录本和单细胞计数。[sam_sink.cpp](runtime/sam_sink.cpp) 处理标签与输出规则。SAM 文件和 BAM 压缩、坐标排序分别由 [file_sink.cpp](output/file_sink.cpp)、[bam_sink.cpp](output/bam_sink.cpp)、[bam_sort.cpp](output/bam_sort.cpp) 负责。默认不同片段的输出顺序可能随线程调度变化。
- 线程退出后，调度器先释放持有搜索索引的流水线，再按批次编号归并剪接观察值，汇总统计并完成输出。Solo 在此时完成条形码解析、UMI 归并及矩阵写出。需要校正标签时，处理器保留到坐标排序写出末尾。

## 数据结构、坐标和生命周期

| 类型或字段 | 含义、所有权与修改影响 |
| --- | --- |
| [ReferenceLease 和 ReferenceView](reference/view.hpp) | 前者共享只读参考的所有权，后者借用序列与元数据。更换参考时还需核对索引身份、合成位点、窗口代次及输出参考。 |
| [SearchIndexLease](index/backend.hpp) 和 [SuffixArrayIndex](index/suffix_array_index.hpp) | 后缀秩指向当前索引。改动打包方式或前缀表时，同时检查序列化、加载、运行时插入、扩展表以及种子解码。 |
| [RawFragment 和 ReadBatch](reads/raw.hpp) | 一条单端读段或一对双端读段构成一个片段。`FragmentId.ordinal` 从 0 开始，跨文件组连续。批次号用于提交和归并，不能替代片段序号。 |
| [MappingRead 和 ReadBudget](reads/model.hpp) | 序列向量由类型化的读段对象持有。双端的 `legacy_Lread` 包含分隔符，`biological_bases` 不包含。合并重叠区域后要沿用双端错配预算。 |
| [SeedBatch](seed_search/delivery.hpp) | 保存种子、命中句柄和访问来源。部分访问路径复用线程工作区。若需跨读段保留命中，应在工作区复用前取得拥有数据的副本。 |
| [WindowBatch](window/model.hpp) | 窗口保留稳定编号、方向、存活状态、锚点和种子顺序。首尾 bin 均包含，窗口内的读段起点按该窗口方向解释。 |
| [PathState](stitching/krinon_state.hpp) | 记录开放末端、路径历史、计分和用量。改变影响后继的字段时，同时检查相等性、哈希、路径合并和可复用转移的条件。 |
| [CandidateSet](stitching/candidate.hpp) 和 [SelectionResult](selection/model.hpp) | 候选值按 ID 存放。窗口顺序、最佳候选 ID、输出顺序和主比对标志是不同信息。修改字段时检查结果缓存编解码、原坐标投影、嵌合检测、SAM 和统计。 |
| [FragmentEffects](pipeline/effects.hpp) 和 [OutputBatch](output/sink.hpp) | 前者属于一个片段。输出端须在投影字段有效时编码。后者拥有批次字节、条形码和原始记录，提交后所有权移交写出方。 |
| [StageWorkspace](common/workspace.hpp) | 每个线程为已绑定的算法创建自己的工作区。不要在不同后端或参考之间交换工作区。重置时可以保留容量，但必须清空上一片段的逻辑状态。 |

**坐标示例**。若第一端剪切后长 100、第二端长 80，组合读段中第一端占 `[0,100)`，第 100 位是分隔符，第二端占 `[101,181)`。可参与匹配的碱基有 180 个。分段的右端不包含在内，而 `SuffixSeedPiece` 的 `sa_begin` 与 `sa_end` 都包含在内，二者相等表示一个命中。图拼接的 `read_end` 和 `genome_end` 也包含末位。基因组偏移通常以整个参考为原点，SAM POS 则是染色体内从 1 起算的位置。跨模块传递前先确认原点、方向和末端约定。

## 更换或比较算法

| 修改目标 | 先看实现与接口 | 最先运行的测试 |
| --- | --- | --- |
| 排序、压缩和前缀表 | [sais.cpp](index/sais.cpp)、[wide_suffix_array.cpp](index/wide_suffix_array.cpp)、[star_rank.cpp](index/star_rank.cpp)、[packed_suffix_array.cpp](index/packed_suffix_array.cpp)、[star_prefix.cpp](index/star_prefix.cpp) | `sais_correctness`、`star_rank_correctness`、`packed_suffix_array`、`genome_generate_smoke` |
| 替换种子匹配方式 | [ISeedFinder](seed_search/interface.hpp)、[KrinonSeedSearch::searchKernel](seed_search/krinon_search.cpp)、[StarSeedSearch::search](seed_search/star_search.cpp)。只改后缀搜索时可继续使用 [ISuffixSeedSearch](seed_search/sa_delivery.hpp) 和命中交付逻辑。 | `seed_binding_smoke`、`krinon_backends`、`krinon_seed_equivalence_k*` |
| 修改搜索扩展行 | [krinon_extension.cpp](index/krinon_extension.cpp)、[seed_index_builder.cpp](tools/seed_index_builder.cpp)、[lane_bounds.hpp](seed_search/lane_bounds.hpp)、[layer_bounds.hpp](seed_search/layer_bounds.hpp) | `seed_layer`、`seed_index_builder`、`krinon_index_rows` |
| 改变锚点或窗口分配 | [IWindowBuilder](window/interface.hpp)、[krinon_window.cpp](window/krinon_window.cpp)、[star_window.cpp](window/star_window.cpp) 的 `build` 与分配逻辑 | `window_workspace_reuse`、`krinon_backends` |
| 改变连接评分、图搜索或剪枝 | [TransitionEngine::join](stitching/krinon_transition.cpp)、[GraphWorkspace::solve](stitching/krinon_stitch.cpp)、[krinon_bound.cpp](stitching/krinon_bound.cpp)。兼容路径从 [star_stitch.cpp](stitching/star_stitch.cpp) 到 [stitchWindowAligns](stitching/stitch_window.cpp) 和 [stitchAlignToTranscript](stitching/stitch_segments.cpp)。 | `krinon_dp`、`se_stitch_workspace`、`merged_score` |
| 修改主比对和多重命中过滤 | [select 和 filterRead](selection/star_select.cpp)、[selection_memo.hpp](pipeline/single_end/selection_memo.hpp)、[resolved_codec.cpp](pipeline/single_end/resolved_codec.cpp) | `primary_selection`、`selection_memo`、`single_projection_test` |
| 修改嵌合搜索和断点 | [Detector::detect](chimeric/detector.cpp)、[search.cpp](chimeric/search.cpp)、[junction.cpp](chimeric/junction.cpp) | `chimeric`、`merged_score` |
| 调整剪接表或计数 | [collectJunctions 与 finalizeJunctions](splice_junction/star_junction.cpp)、[gene_counts.cpp](quantification/gene_counts.cpp)、[processor.cpp](solo/processor.cpp)、[umi.cpp](solo/umi.cpp) | `twopass`、`quantification`、`solo_partition` |
| 调整读写并发、BAM 分桶或排序 | [ParallelFastqSource::next](reads/fastq.cpp)、[runParallelAlignment](runtime/alignment_scheduler.cpp)、[sortBin](output/bam_sort.cpp)、[bgzf.cpp](output/bgzf.cpp) | `parallel_fastq_test`、`parallel_stream_test`、`io_faults_test`、`alignment_scheduler_test`、`bam_output` |

例如要比较两种窗口算法，可固定同一索引、同一输入和线程数，显式指定 `--seed-backend krinon --stitch-backend krinon`，只切换 `--window-backend star` 与 `--window-backend krinon`。单端比较时可同时设置 `KRINON_SE_CANDIDATE=legacy KRINON_SE_MEMO=0`，排除专用快速路径和缓存的影响。先用 [window-trace](tools/trace/window_trace.cpp) 定位首次窗口差异，再比较完整输出。计时使用 `--profile-runtime`。单端的 `--profile-stages` 会逐阶段计时，并关闭某些快速路径，不能直接代表默认性能。

要增加独立实现，在相应目录实现现有接口、注册构建源，并在 [runtime/mapping_backends.cpp](runtime/mapping_backends.cpp) 增加绑定分支。若需要新的命令行名字，同步检查 [align_reads.cpp](cli/align_reads.cpp)、位置参数入口、帮助文本和诊断工具。对照测试应覆盖相同分数下的候选顺序、提前停止、工作区复用及容量边界。修改共享原语时另加固定预期值的测试，避免两个后端共同依赖错误的结果。
