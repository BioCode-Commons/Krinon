# 文件职责

[编译与测试](README.md) · [架构与算法指南](../docs/ARCHITECTURE.zh-CN.md) · [重构与验证报告](../docs/VALIDATION.zh-CN.md)

以下按目录列出 Git 跟踪的项目文件。

## 根目录

| 文件 | 职责 |
| --- | --- |
| [CMakeLists.txt](CMakeLists.txt) | 默认以 Release 模式构建，沿用编译器默认的处理器架构，定义程序库、命令、工具和测试。 |
| [FILES.md](FILES.md) | 完整的英文逐文件职责说明。 |
| [FILES.zh-CN.md](FILES.zh-CN.md) | 完整的中文逐文件职责说明。 |
| [README.md](README.md) | 编译与测试命令、项目导航和历史性能数据。 |

## annotation

| 文件 | 职责 |
| --- | --- |
| [annotation/chain.cpp](annotation/chain.cpp) | 沿 chain 区块转换 GTF 坐标。 |
| [annotation/chain.hpp](annotation/chain.hpp) | `liftOverGtf` 指定 chain、GTF 输入和坐标转换输出。 |
| [annotation/config.hpp](annotation/config.hpp) | GTF 与 SJDB 注释参数。 |
| [annotation/gtf_loader.cpp](annotation/gtf_loader.cpp) | 解析 GTF 属性和外显子行、保留首次出现 ID，并推导有序剪接候选。 |
| [annotation/gtf_loader.hpp](annotation/gtf_loader.hpp) | 声明 GTF 注释目录加载和从外显子推导剪接候选的适配器。 |
| [annotation/junction_database.cpp](annotation/junction_database.cpp) | 计算剪接 motif 和重复位移、处理候选优先级、去重并生成 SJDB 条目。 |
| [annotation/junction_database.hpp](annotation/junction_database.hpp) | 声明剪接位点规范化和数据库准备接口，预留合成序列适配接口。 |
| [annotation/junction_file.cpp](annotation/junction_file.cpp) | 读取外部剪接位点坐标。 |
| [annotation/junction_file.hpp](annotation/junction_file.hpp) | `readJunctions` 声明外部剪接表的读取入口。 |
| [annotation/model.hpp](annotation/model.hpp) | 基因、转录本、外显子及剪接注释类型。 |
| [annotation/service.hpp](annotation/service.hpp) | 定义注释加载、注释表写出和剪接数据库准备接口。 |
| [annotation/table_writer.cpp](annotation/table_writer.cpp) | 按既有坐标及排序规则写出注释表、sjdbInfo 和 sjdbList 文件。 |
| [annotation/table_writer.hpp](annotation/table_writer.hpp) | 声明 STAR 兼容的基因、转录本、外显子、GTF 剪接及已准备 SJDB 表写出接口。 |
| [annotation/transform.cpp](annotation/transform.cpp) | 根据变异转换参考序列并记录原坐标区块。 |
| [annotation/transform.hpp](annotation/transform.hpp) | `ReferenceTransform` 保存变换后的参考和还原坐标所需的区块。 |

## bam

| 文件 | 职责 |
| --- | --- |
| [bam/duplicates.cpp](bam/duplicates.cpp) | 按组检测和标记双端 BAM 重复读段。 |
| [bam/processing.hpp](bam/processing.hpp) | 轨道生成和重复标记的参数及调用入口。 |
| [bam/reader.cpp](bam/reader.cpp) | 按流解码和校验 BAM 记录。 |
| [bam/reader.hpp](bam/reader.hpp) | `Reader` 定义 BAM 流、参考序列条目和解码后的记录。 |
| [bam/signal.cpp](bam/signal.cpp) | 汇总覆盖度并输出 bedGraph 或 wiggle。 |

## chimeric

| 文件 | 职责 |
| --- | --- |
| [chimeric/config.hpp](chimeric/config.hpp) | 嵌合检测阈值、输出模式和双端几何约束。 |
| [chimeric/detector.cpp](chimeric/detector.cpp) | 按嵌合比对条件筛选片段并报告结果。 |
| [chimeric/detector.hpp](chimeric/detector.hpp) | `Detector` 把嵌合搜索及报告逻辑接入比对流水线。 |
| [chimeric/junction.cpp](chimeric/junction.cpp) | 确定两段之间的断点并计算得分。 |
| [chimeric/junction.hpp](chimeric/junction.hpp) | `Segment`、`Arm`、`Junction` 描述参与断点搜索的两段比对和连接结果。 |
| [chimeric/records.cpp](chimeric/records.cpp) | 将分段比对转换为 SAM 和 BAM 记录。 |
| [chimeric/records.hpp](chimeric/records.hpp) | `RecordInput`、`Records` 定义嵌合记录的输入字段和输出集合。 |
| [chimeric/search.cpp](chimeric/search.cpp) | 按得分阈值搜索相容的片段对。 |
| [chimeric/segments.cpp](chimeric/segments.cpp) | 计算嵌合片段的坐标和候选信息。 |

## cli

| 文件 | 职责 |
| --- | --- |
| [cli/align_options.cpp](cli/align_options.cpp) | 解析种子、窗口、评分和过滤参数。 |
| [cli/align_options.hpp](cli/align_options.hpp) | `parseAlignOption` 识别比对参数并更新配置。 |
| [cli/align_paired.cpp](cli/align_paired.cpp) | 解析双端命令行参数，报告运行时间和比对结果。 |
| [cli/align_paired.hpp](cli/align_paired.hpp) | 双端比对命令行入口。 |
| [cli/align_reads.cpp](cli/align_reads.cpp) | 解析和校验比对参数，按运行模式或读段布局选择入口。 |
| [cli/align_reads.hpp](cli/align_reads.hpp) | STAR 风格比对入口声明。 |
| [cli/align_single.cpp](cli/align_single.cpp) | 解析单端命令，按索引选择默认配置，报告耗时和输出数量。 |
| [cli/align_single.hpp](cli/align_single.hpp) | 单端比对命令行入口。 |
| [cli/bam_options.cpp](cli/bam_options.cpp) | 解析 BAM 后处理参数并选择操作。 |
| [cli/bam_options.hpp](cli/bam_options.hpp) | `BamProcessing` 保存 BAM 处理的输入、操作和输出选项。 |
| [cli/clip_options.cpp](cli/clip_options.cpp) | 为各端配置接头和末端剪切规则。 |
| [cli/clip_options.hpp](cli/clip_options.hpp) | `ClipOptions` 设置各端的固定剪切长度和接头序列。 |
| [cli/genome_generate.cpp](cli/genome_generate.cpp) | 构建和验证基因组索引，写出构建清单，并将升级后的索引保存到独立目录。 |
| [cli/genome_generate.hpp](cli/genome_generate.hpp) | GenomeGenerate 命令行入口。 |
| [cli/genome_load.cpp](cli/genome_load.cpp) | 预读或释放参考序列和索引的文件缓存页。 |
| [cli/genome_load.hpp](cli/genome_load.hpp) | `GenomeLoad` 定义参考文件的缓存模式和管理入口。 |
| [cli/input_options.cpp](cli/input_options.cpp) | 处理文件清单、输入格式、路径前缀与读取命令。 |
| [cli/input_options.hpp](cli/input_options.hpp) | `InputOptions` 保存输入文件组、数据格式与读取命令。 |
| [cli/lift_over.cpp](cli/lift_over.cpp) | 处理 GTF 坐标转换命令。 |
| [cli/lift_over.hpp](cli/lift_over.hpp) | `runLiftOver` 提供 GTF 坐标转换的命令行入口。 |
| [cli/main.cpp](cli/main.cpp) | 分派命令，说明程序怎样根据索引和显式参数选择比对实现。 |
| [cli/parameters.cpp](cli/parameters.cpp) | 展开参数文件，处理优先级并管理参数字符串生命周期。 |
| [cli/parameters.hpp](cli/parameters.hpp) | `Parameters` 持有展开后的参数字符串和指向它们的指针。 |
| [cli/sam_options.cpp](cli/sam_options.cpp) | 解析和校验 SAM 标签、读组和输出选项。 |
| [cli/sam_options.hpp](cli/sam_options.hpp) | `parseSamOption`、`finishSamOptions` 分开处理选项读取和整体校验。 |
| [cli/solo.cpp](cli/solo.cpp) | 解析单细胞参数、条形码输入和矩阵过滤命令。 |
| [cli/solo.hpp](cli/solo.hpp) | `prepareSolo` 根据单细胞模式和条形码来源调整输入。 |

## common

| 文件 | 职责 |
| --- | --- |
| [common/backend_options.hpp](common/backend_options.hpp) | 参考和索引适配器共用的带版本后端参数约定。 |
| [common/barcode.hpp](common/barcode.hpp) | 按片段序号访问条形码数据。 |
| [common/binary.hpp](common/binary.hpp) | 二进制序列化辅助函数。 |
| [common/compatibility_limits.hpp](common/compatibility_limits.hpp) | STAR 兼容性与容量限制。 |
| [common/directories.hpp](common/directories.hpp) | 创建输出目录并设置权限。 |
| [common/fastx.hpp](common/fastx.hpp) | 保留下游输出所需的原读段和输入标签。 |
| [common/file_identity.cpp](common/file_identity.cpp) | 文件哈希与身份校验。 |
| [common/file_identity.hpp](common/file_identity.hpp) | 文件哈希与身份校验。 |
| [common/novel_junctions.hpp](common/novel_junctions.hpp) | 两轮 BySJout 处理共用的已接受内含子区间。 |
| [common/sha256.cpp](common/sha256.cpp) | SHA-256 摘要计算。 |
| [common/sha256.hpp](common/sha256.hpp) | SHA-256 摘要计算。 |
| [common/stage.hpp](common/stage.hpp) | 独立于具体阶段的算法终止标记及诊断值类型。 |
| [common/temporary_file.hpp](common/temporary_file.hpp) | 管理临时文件句柄的生命周期。 |
| [common/types.hpp](common/types.hpp) | 坐标、标识、结果与错误基础类型。 |
| [common/unavailable.hpp](common/unavailable.hpp) | 为后端配置问题构造 `ErrorKind::Config` 错误。 |
| [common/workspace.hpp](common/workspace.hpp) | 定义各后端通用的算法内核与工作区标识、生命周期和内存预算。 |

## index

| 文件 | 职责 |
| --- | --- |
| [index/backend.hpp](index/backend.hpp) | 定义各格式共用的搜索索引标识、能力、租约及构建、加载和更新接口。 |
| [index/deep.hpp](index/deep.hpp) | 多层前缀树的块布局和偏移量。 |
| [index/extension.cpp](index/extension.cpp) | 可选索引扩展的绑定及身份校验。 |
| [index/extension.hpp](index/extension.hpp) | 可选索引扩展的绑定及身份校验。 |
| [index/junction_insert.cpp](index/junction_insert.cpp) | 将新增序列和剪接后缀合并到已有后缀排序中。 |
| [index/junction_insert.hpp](index/junction_insert.hpp) | `insertJunctions` 声明向参考和后缀数组插入新增序列的操作。 |
| [index/junction_search.cpp](index/junction_search.cpp) | 插入参考序列或剪接位点后构造内存搜索表。 |
| [index/junction_search.hpp](index/junction_search.hpp) | `JunctionSearchTables` 持有插入后重建的内存查询表。 |
| [index/krinon_extension.cpp](index/krinon_extension.cpp) | 构建和持久化独立 Krinon 搜索扩展。 |
| [index/krinon_extension.hpp](index/krinon_extension.hpp) | 压缩前缀、尾部采样和 LCP 扩展接口。 |
| [index/lanes.hpp](index/lanes.hpp) | 定义定长扩展行内的采样键和树节点。 |
| [index/layer.hpp](index/layer.hpp) | 计算包含终止符的前缀分组偏移。 |
| [index/mapped_index_file.hpp](index/mapped_index_file.hpp) | 预载只读索引映射及共享所有权，供核心 SA 与 Krinon 辅助索引表复用。 |
| [index/native_index.hpp](index/native_index.hpp) | 保留的 STAR 原生 SA、前缀表、合成序列布局约定。产品索引使用 SuffixArrayIndex。 |
| [index/packed_suffix_array.cpp](index/packed_suffix_array.cpp) | 压缩构造、带可读尾部的映射视图、共享所有权及按 STAR 方式直接读写 packed entries。 |
| [index/packed_suffix_array.hpp](index/packed_suffix_array.hpp) | SA/SAi 低位优先压缩访问，33 bit 连续 reader 与区间起点预取。支持拥有型或只读映射存储。 |
| [index/physical_sequence.cpp](index/physical_sequence.cpp) | 后缀排序用的物理参考序列。 |
| [index/physical_sequence.hpp](index/physical_sequence.hpp) | 后缀排序用的物理参考序列。 |
| [index/sais.cpp](index/sais.cpp) | SA-IS 后缀数组构建。 |
| [index/sais.hpp](index/sais.hpp) | SA-IS 后缀数组构建。 |
| [index/sparse_uniqueness.cpp](index/sparse_uniqueness.cpp) | 判断后缀复用所需的稀疏唯一性信息。 |
| [index/sparse_uniqueness.hpp](index/sparse_uniqueness.hpp) | `SparseUniqueness` 利用每八个位置采样一次的公共前缀上界判定唯一性。 |
| [index/star_prefix.cpp](index/star_prefix.cpp) | STAR 多级压缩 SAi 构造、直接加载及旧前缀区间的诊断适配。 |
| [index/star_rank.cpp](index/star_rank.cpp) | 与 STAR 一致的后缀秩归一化。 |
| [index/star_rank.hpp](index/star_rank.hpp) | 与 STAR 一致的后缀秩归一化。 |
| [index/suffix_array.hpp](index/suffix_array.hpp) | 可替换后缀数组生成接口。 |
| [index/suffix_array_index.cpp](index/suffix_array_index.cpp) | 构建、加载和保存 v4 索引，转换 v2 和 v3 索引。加载时检查文件头、参考标识和存储布局，再映射索引数据。 |
| [index/suffix_array_index.hpp](index/suffix_array_index.hpp) | 定义后缀数组后端、STAR 多级压缩前缀及用于诊断的旧版区间展开接口。 |
| [index/suffix_text.hpp](index/suffix_text.hpp) | 在共享参考上借用物理后缀视图。 |
| [index/wide_suffix_array.cpp](index/wide_suffix_array.cpp) | 内部 64 位 SA-IS 构建及 STAR 秩辅助实现，保留已有公共接口。 |
| [index/wide_suffix_array.hpp](index/wide_suffix_array.hpp) | 内部 64 位 SA-IS 构建及 STAR 秩辅助实现，保留已有公共接口。 |

## output

| 文件 | 职责 |
| --- | --- |
| [output/bam_codec.cpp](output/bam_codec.cpp) | 编码 BAM 头和比对记录。 |
| [output/bam_codec.hpp](output/bam_codec.hpp) | `BamCodec` 提供 BAM 头和记录的编码方法。 |
| [output/bam_sink.cpp](output/bam_sink.cpp) | 调度和完成 BAM 输出。 |
| [output/bam_sink.hpp](output/bam_sink.hpp) | `makeBamSink` 按输出配置创建 BAM 写出端。 |
| [output/bam_sort.cpp](output/bam_sort.cpp) | 按基因组坐标分桶，在内存限制内排序并依次写出。 |
| [output/bam_sort.hpp](output/bam_sort.hpp) | `BamSort` 管理按坐标分桶、内存预算和排序写出。 |
| [output/bgzf.cpp](output/bgzf.cpp) | 对 BAM 输出进行 BGZF 分块压缩。 |
| [output/bgzf.hpp](output/bgzf.hpp) | `BgzfEncoder` 管理压缩块缓冲区和编码状态。 |
| [output/file_sink.cpp](output/file_sink.cpp) | SAM 区间原子预留和并发 pwrite。最终 SJ/统计输出。 |
| [output/options.hpp](output/options.hpp) | 输出通道、顺序、容量限制与压缩配置。 |
| [output/sink.hpp](output/sink.hpp) | 输出 sink 契约及可选 concurrentWrites 能力。 |
| [output/stream_sink.cpp](output/stream_sink.cpp) | 选择比对输出方式并处理标准输出。 |
| [output/target.hpp](output/target.hpp) | 管理输出文件和标准输出目标。 |

## pipeline

| 文件 | 职责 |
| --- | --- |
| [pipeline/effects.hpp](pipeline/effects.hpp) | 单条 read 的输出、剪接位点与统计结果。 |
| [pipeline/paired_end/chimeric_candidates.hpp](pipeline/paired_end/chimeric_candidates.hpp) | 保留投影回双端之前的合并读段候选供嵌合检测使用。 |
| [pipeline/paired_end/mapping_composition.cpp](pipeline/paired_end/mapping_composition.cpp) | 双端候选 mapper 的组装。 |
| [pipeline/paired_end/mapping_interface.hpp](pipeline/paired_end/mapping_interface.hpp) | 双端候选 mapper 接口与组装参数。使用拼接模块提供的内核接口。 |
| [pipeline/paired_end/overlap.hpp](pipeline/paired_end/overlap.hpp) | 定义双端重叠处理接口，复用单端候选生成器完成合并读段的比对和结果校正。 |
| [pipeline/paired_end/overlap_config.hpp](pipeline/paired_end/overlap_config.hpp) | 双端 read 重叠参数。 |
| [pipeline/paired_end/overlap_state.hpp](pipeline/paired_end/overlap_state.hpp) | 重叠修正状态数据类型。 |
| [pipeline/paired_end/pipeline.cpp](pipeline/paired_end/pipeline.cpp) | 双端比对、选择与投影流水线。 |
| [pipeline/paired_end/pipeline.hpp](pipeline/paired_end/pipeline.hpp) | 双端比对、选择与投影流水线。 |
| [pipeline/paired_end/result.hpp](pipeline/paired_end/result.hpp) | 双端计算结果与追踪数据。 |
| [pipeline/paired_end/star_overlap.cpp](pipeline/paired_end/star_overlap.cpp) | 判断双端重叠，合并后比对并投影回两端。 |
| [pipeline/single_end/anchor_pair.cpp](pipeline/single_end/anchor_pair.cpp) | 直接处理符合条件的唯一整长命中。其他窗口的得分上界均低于入选阈值时，可提前结束搜索。 |
| [pipeline/single_end/anchor_pair.hpp](pipeline/single_end/anchor_pair.hpp) | 声明利用窗口得分上界筛选候选的接口及适用条件。 |
| [pipeline/single_end/mapping_composition.cpp](pipeline/single_end/mapping_composition.cpp) | 单端候选 mapper 的组装。 |
| [pipeline/single_end/mapping_interface.hpp](pipeline/single_end/mapping_interface.hpp) | 单端候选 mapper 接口与组装参数。使用拼接模块提供的内核接口。 |
| [pipeline/single_end/pipeline.cpp](pipeline/single_end/pipeline.cpp) | 依次完成比对、选择和过滤。相同输入可复用已缓存的结果，输出仍使用当前读段的名称和质量值。 |
| [pipeline/single_end/pipeline.hpp](pipeline/single_end/pipeline.hpp) | 声明单端比对流程的接口和复用筛选结果的选项。 |
| [pipeline/single_end/resolved_codec.cpp](pipeline/single_end/resolved_codec.cpp) | 把选中的候选、比对细节和过滤决定编码后存入缓存，在遇到重复读段时还原。 |
| [pipeline/single_end/resolved_codec.hpp](pipeline/single_end/resolved_codec.hpp) | 定义单端缓存的编码缓冲区、解码结果和大小上限。 |
| [pipeline/single_end/result.hpp](pipeline/single_end/result.hpp) | 单端计算结果与追踪数据。 |
| [pipeline/single_end/selection_memo.hpp](pipeline/single_end/selection_memo.hpp) | 分区加锁，用固定容量的缓冲区保存筛选结果。查找时逐一核对序列和允许的错配数。 |

## profiling

| 文件 | 职责 |
| --- | --- |
| [profiling/stage_progress.cpp](profiling/stage_progress.cpp) | 可选的定期阶段耗时汇报。 |
| [profiling/stage_progress.hpp](profiling/stage_progress.hpp) | 可选的定期阶段耗时汇报。 |

## quantification

| 文件 | 职责 |
| --- | --- |
| [quantification/gene_counts.cpp](quantification/gene_counts.cpp) | 查找基因区间并按链方向统计读段。 |
| [quantification/gene_counts.hpp](quantification/gene_counts.hpp) | `GeneIndex`、`GeneCounts` 定义基因区间、候选归属和分链计数。 |
| [quantification/transcript_index.cpp](quantification/transcript_index.cpp) | 将基因组比对投影到相容的转录本。 |
| [quantification/transcript_index.hpp](quantification/transcript_index.hpp) | `TranscriptIndex` 定义转录本区间、投影匹配和剪接状态。 |
| [quantification/transcript_options.hpp](quantification/transcript_options.hpp) | 转录本输出及投影策略。 |
| [quantification/transcript_velocity.cpp](quantification/transcript_velocity.cpp) | 按剪接状态分类 RNA 速率分析所需的转录本证据。 |

## reads

| 文件 | 职责 |
| --- | --- |
| [reads/alignment_input.cpp](reads/alignment_input.cpp) | 从 SAM 或 BAM 还原读段、方向和辅助标签。 |
| [reads/alignment_input.hpp](reads/alignment_input.hpp) | `openAlignmentInput` 将 SAM 或 BAM 输入作为读段源打开。 |
| [reads/batch_limits.cpp](reads/batch_limits.cpp) | 检查输入大小和批次片段数限制。 |
| [reads/clip.cpp](reads/clip.cpp) | 匹配接头并执行固定长度或自适应剪切。 |
| [reads/clip.hpp](reads/clip.hpp) | `MateClipping`、`ReadClipping` 区分单端剪切规则与整个片段的配置。 |
| [reads/dispatch.cpp](reads/dispatch.cpp) | 原始批次到单双端类型化批次的转换。 |
| [reads/fastq.cpp](reads/fastq.cpp) | 并行预读、行边界识别、批次分配及缓冲块安全回收。 |
| [reads/fastq_prepare.cpp](reads/fastq_prepare.cpp) | 保持 read 名称处理、碱基编码、反向互补、双端 spacer 几何及错配预算规则。 |
| [reads/fastq_prepare.hpp](reads/fastq_prepare.hpp) | 默认单双端 FASTQ 预处理入口，与通用可配置准备接口分开。 |
| [reads/input_config.hpp](reads/input_config.hpp) | 输入布局、文件组与 read 数限制。 |
| [reads/lines.hpp](reads/lines.hpp) | 按行读取输入的接口。 |
| [reads/model.hpp](reads/model.hpp) | 原始及预处理后的比对 read 模型。 |
| [reads/parallel_stream.cpp](reads/parallel_stream.cpp) | 在有界队列中并行解析流式记录。 |
| [reads/parallel_stream.hpp](reads/parallel_stream.hpp) | `openParallelStream` 为流式输入创建并行读段源。 |
| [reads/prepare.hpp](reads/prepare.hpp) | 通用可配置单双端批次准备抽象接口。当前产品使用 fastq_prepare.cpp。 |
| [reads/prepare_config.hpp](reads/prepare_config.hpp) | read 预处理参数。 |
| [reads/raw.hpp](reads/raw.hpp) | 原始 FASTQ 批次与可替换读入接口。 |
| [reads/record.hpp](reads/record.hpp) | 统一处理读段头、质量值和条形码。 |
| [reads/stream.cpp](reads/stream.cpp) | 选择输入流并提供串行解析。 |
| [reads/stream.hpp](reads/stream.hpp) | `requiresStream`、`openStream` 判断何时使用流并创建读段源。 |
| [reads/stream_input.cpp](reads/stream_input.cpp) | 逐行读取文件、gzip 数据和外部命令输出。 |
| [reads/stream_input.hpp](reads/stream_input.hpp) | `StreamInput` 从文件、gzip 流或命令输出中逐行读取。 |

## reference

| 文件 | 职责 |
| --- | --- |
| [reference/genome.cpp](reference/genome.cpp) | 读写参考序列并校验参考数据的标识。 |
| [reference/genome.hpp](reference/genome.hpp) | 管理参考序列的存储，提供只读访问接口。 |
| [reference/synthetic_junction.cpp](reference/synthetic_junction.cpp) | 构造合成剪接序列及填充，保持参考文件布局。 |
| [reference/synthetic_junction.hpp](reference/synthetic_junction.hpp) | 声明从已准备剪接条目构造合成 donor/acceptor 参考序列的函数。 |
| [reference/view.hpp](reference/view.hpp) | 参考序列视图、元数据与租约。 |

## runtime

| 文件 | 职责 |
| --- | --- |
| [runtime/align_config.hpp](runtime/align_config.hpp) | 从运行参数推导窗口几何和拼接配置。 |
| [runtime/alignment_scheduler.cpp](runtime/alignment_scheduler.cpp) | 调度并行比对与 BySJout 重放，处理取消并按批次序号归并剪接位点。 |
| [runtime/alignment_scheduler.hpp](runtime/alignment_scheduler.hpp) | 并行比对入口和 worker 局部统计/SJ 归并。 |
| [runtime/alignment_setup.hpp](runtime/alignment_setup.hpp) | 共用种子计划、SAM 设置、输入输出组装和工作线程资源移交。 |
| [runtime/backend_names.hpp](runtime/backend_names.hpp) | 运行计划使用的后端标识。 |
| [runtime/commit.hpp](runtime/commit.hpp) | 保留的 worker 提交和去重契约。已实现的产品提交路径在 alignment_scheduler.cpp。 |
| [runtime/defaults.cpp](runtime/defaults.cpp) | 设置评分、选择、过滤和 SAM 输出的默认参数。常规单端比对将 `join_collinear_seeds` 设为 `false`。 |
| [runtime/defaults.hpp](runtime/defaults.hpp) | 声明产品路径使用的默认 STAR 兼容参数配置。 |
| [runtime/deferred_reads.cpp](runtime/deferred_reads.cpp) | 暂存并重放 BySJout 延迟处理的读段。 |
| [runtime/deferred_reads.hpp](runtime/deferred_reads.hpp) | `DeferredReads` 管理单个工作线程的暂存文件和重放进度。 |
| [runtime/execution_config.hpp](runtime/execution_config.hpp) | 运行期执行参数。 |
| [runtime/mapping_backends.cpp](runtime/mapping_backends.cpp) | 校验 Krinon 种子搜索所需的扩展文件，为种子搜索、建窗和拼接分别绑定实现。 |
| [runtime/mapping_backends.hpp](runtime/mapping_backends.hpp) | 声明三个阶段的 Krinon 默认后端、扩展检查和绑定接口。 |
| [runtime/paired_alignment.cpp](runtime/paired_alignment.cpp) | 组装双端流水线和可选的合并读段比对器，启动工作线程。 |
| [runtime/paired_alignment.hpp](runtime/paired_alignment.hpp) | 双端 FASTQ 到 SAM 的运行选项、报告及入口函数。 |
| [runtime/paired_plan.hpp](runtime/paired_plan.hpp) | 双端运行计划。 |
| [runtime/paired_runner.cpp](runtime/paired_runner.cpp) | 旧双端入口返回 `ErrorKind::Config`。命令行调用 `paired_alignment.cpp` 中的 `runPairedSam`。 |
| [runtime/paired_runner.hpp](runtime/paired_runner.hpp) | 保留的通用双端 runner 接口。 |
| [runtime/plan.hpp](runtime/plan.hpp) | 运行阶段计划数据类型。 |
| [runtime/planner.cpp](runtime/planner.cpp) | 保留旧版单遍运行规划接口，`prepare` 返回 `ErrorKind::Config`。 |
| [runtime/planner.hpp](runtime/planner.hpp) | 通用单遍运行规划接口。 |
| [runtime/quant_config.hpp](runtime/quant_config.hpp) | 基因、转录本和单细胞定量设置。 |
| [runtime/quant_sink.cpp](runtime/quant_sink.cpp) | 在 SAM 输出截断前进行计数和转录本输出。 |
| [runtime/quant_sink.hpp](runtime/quant_sink.hpp) | `attachQuantification` 将基因、转录本和单细胞计数接入输出。 |
| [runtime/reference_service.cpp](runtime/reference_service.cpp) | 协调参考构建/加载、GTF/SJDB 准备、注释表写出和新参考版本发布。 |
| [runtime/reference_service.hpp](runtime/reference_service.hpp) | 参考构建、加载、注释应用请求及服务接口，组合参考与注释模块。 |
| [runtime/report.hpp](runtime/report.hpp) | 运行报告数据类型。 |
| [runtime/reporting_reference.hpp](runtime/reporting_reference.hpp) | 选择报告坐标所用的参考序列并保持其有效。 |
| [runtime/resources.hpp](runtime/resources.hpp) | 管理单双端共用的参考、索引、种子计划和配置的生命周期。 |
| [runtime/run_config.hpp](runtime/run_config.hpp) | 解析后的运行参数及来源。 |
| [runtime/sam_sink.cpp](runtime/sam_sink.cpp) | 处理 SAM 标签和输出过滤，将标记为 `count_as_unmapped_all` 的片段写入 FASTX 文件。 |
| [runtime/sam_sink.hpp](runtime/sam_sink.hpp) | `addSamOptions` 配置 SAM 标签、输出过滤和可选的 FASTX 导出。 |
| [runtime/single_alignment.cpp](runtime/single_alignment.cpp) | 组装单端流水线，选择候选与缓存策略，启动普通或分阶段计时流程。 |
| [runtime/single_alignment.hpp](runtime/single_alignment.hpp) | 单端 FASTQ 到 SAM 的运行选项、报告及入口函数。 |
| [runtime/single_plan.hpp](runtime/single_plan.hpp) | 单端运行计划。 |
| [runtime/single_profile.cpp](runtime/single_profile.cpp) | 单端分阶段计时与工作线程结果归并。 |
| [runtime/single_profile.hpp](runtime/single_profile.hpp) | `SingleStageProfile` 借用比对对象并组织各阶段的独立计时。 |
| [runtime/single_runner.cpp](runtime/single_runner.cpp) | 旧单端入口返回 `ErrorKind::Config`。命令行调用 `single_alignment.cpp` 中的 `runSingleSam`。 |
| [runtime/single_runner.hpp](runtime/single_runner.hpp) | 保留的通用单端 runner 接口。 |
| [runtime/transcript_writer.cpp](runtime/transcript_writer.cpp) | 选择转录本比对并写出 BAM。 |
| [runtime/transcript_writer.hpp](runtime/transcript_writer.hpp) | `TranscriptWriter` 管理转录本比对的选择和 BAM 写出。 |
| [runtime/two_pass.cpp](runtime/two_pass.cpp) | 向当前参考序列和索引插入额外序列与剪接位点。 |
| [runtime/two_pass.hpp](runtime/two_pass.hpp) | 控制两遍比对并将第一遍发现的位点交给第二遍。 |
| [runtime/variant_mapping.cpp](runtime/variant_mapping.cpp) | 标注变异并执行 WASP 重比对。 |
| [runtime/variant_mapping.hpp](runtime/variant_mapping.hpp) | `withVariants` 将变异标注和 WASP 重比对接入片段处理。 |

## sam

| 文件 | 职责 |
| --- | --- |
| [sam/attributes.cpp](sam/attributes.cpp) | 处理 SAM 头字段、标签和读组。 |
| [sam/attributes.hpp](sam/attributes.hpp) | `SamAttributes`、`AttributeWriter` 配置并写出读组与可选标签。 |
| [sam/config.hpp](sam/config.hpp) | SAM 输出参数。 |
| [sam/encode.cpp](sam/encode.cpp) | 编码 SAM 头、记录和有序可选字段，按读段端别将 `projected.unmapped` 中的记录编码为 FASTX。 |
| [sam/encode.hpp](sam/encode.hpp) | 定义编码后的片段类型和 SAM 头、记录的编码接口。输出模块负责将编码结果写入文件。 |
| [sam/model.hpp](sam/model.hpp) | SAM 投影输出的数据类型。 |
| [sam/original_coordinates.cpp](sam/original_coordinates.cpp) | 将转换后的参考坐标还原到原始基因组。 |
| [sam/original_coordinates.hpp](sam/original_coordinates.hpp) | `OriginalCoordinates` 保存从转换后参考到原始坐标的映射。 |
| [sam/paired_projector.hpp](sam/paired_projector.hpp) | 双端 SAM 投影接口。 |
| [sam/single_projector.hpp](sam/single_projector.hpp) | 单端 SAM 投影接口。 |
| [sam/star_paired.cpp](sam/star_paired.cpp) | 与 STAR 一致的双端 SAM 投影。 |
| [sam/star_paired.hpp](sam/star_paired.hpp) | 与 STAR 一致的双端 SAM 投影。 |
| [sam/star_single.cpp](sam/star_single.cpp) | 与 STAR 一致的单端 SAM 投影。 |
| [sam/star_single.hpp](sam/star_single.hpp) | 与 STAR 一致的单端 SAM 投影。 |
| [sam/variants.cpp](sam/variants.cpp) | 建立 VCF 查询索引并标注重叠等位基因。 |
| [sam/variants.hpp](sam/variants.hpp) | `VariantIndex` 提供 VCF 位点查询和等位基因命中信息。 |

## seed_search

| 文件 | 职责 |
| --- | --- |
| [seed_search/base_compare.hpp](seed_search/base_compare.hpp) | STAR 唯一命中延伸时按机器字在指定范围内比较，保留首个差异位置和反向基因组的 N 排序规则。 |
| [seed_search/byte_seed_suffix.hpp](seed_search/byte_seed_suffix.hpp) | 按方向读取后缀字节。 |
| [seed_search/config.hpp](seed_search/config.hpp) | 种子搜索参数。 |
| [seed_search/delivery.hpp](seed_search/delivery.hpp) | 定义种子批次，以及访问命中、坐标和指定区域内匹配片段的接口。 |
| [seed_search/interface.hpp](seed_search/interface.hpp) | 声明种子查找器、创建查找器的接口和单端建窗专用的搜索入口。 |
| [seed_search/junction_projection.hpp](seed_search/junction_projection.hpp) | 保留的 STAR 合成命中拆分声明。共用产品命中投影实际在 sa_delivery.cpp 中实现。 |
| [seed_search/krinon_search.cpp](seed_search/krinon_search.cpp) | 查找精确的后缀区间，复用已完成的搜索。对符合条件的唯一整长命中，直接换算反向坐标。 |
| [seed_search/krinon_search.hpp](seed_search/krinon_search.hpp) | 声明 Krinon 种子查询、搜索状态和单端搜索接口。 |
| [seed_search/lane_bounds.hpp](seed_search/lane_bounds.hpp) | 在有序键行内定位查找范围。 |
| [seed_search/layer_bounds.hpp](seed_search/layer_bounds.hpp) | 利用分层前缀行缩小后缀查找范围。 |
| [seed_search/native_capability.hpp](seed_search/native_capability.hpp) | 检查当前查找器和参考序列对直接按字节搜索种子的支持情况。 |
| [seed_search/native_trace.hpp](seed_search/native_trace.hpp) | 可选的 STAR SA 秩种子追踪值类型，与索引和逻辑命中接口分开。 |
| [seed_search/plan.hpp](seed_search/plan.hpp) | 种子搜索绑定计划。 |
| [seed_search/sa_delivery.cpp](seed_search/sa_delivery.cpp) | 将后缀数组命中投影到基因组坐标，拆分跨剪接位点的命中，返回所选窗口内的命中块。 |
| [seed_search/sa_delivery.hpp](seed_search/sa_delivery.hpp) | 定义可复用分段、闭合后缀区间、提前结束标记和搜索器工厂。 |
| [seed_search/sampled_bound.hpp](seed_search/sampled_bound.hpp) | 根据预先计算的采样秩和前缀长度，恢复唯一后缀命中的匹配界限。 |
| [seed_search/shared_seed_compare.hpp](seed_search/shared_seed_compare.hpp) | 在共用参考序列上按链方向比较前缀。 |
| [seed_search/star_search.cpp](seed_search/star_search.cpp) | 现有 STAR 兼容多级 SAi/MMP 搜索和 seed 反向插入。绑定共用后缀交付设施。 |
| [seed_search/star_search.hpp](seed_search/star_search.hpp) | 与 STAR 一致的种子搜索。 |

## selection

| 文件 | 职责 |
| --- | --- |
| [selection/config.hpp](selection/config.hpp) | 候选选择与 read 过滤参数。 |
| [selection/interface.hpp](selection/interface.hpp) | 单双端共用的比对选择接口。 |
| [selection/model.hpp](selection/model.hpp) | 定义选择与过滤结果、私有随机数状态，并声明状态快照和恢复函数。 |
| [selection/star_select.cpp](selection/star_select.cpp) | 候选排序、多重比对选择与过滤。 |
| [selection/star_select.hpp](selection/star_select.hpp) | 候选排序、多重比对选择与过滤。 |

## solo

| 文件 | 职责 |
| --- | --- |
| [solo/barcode.cpp](solo/barcode.cpp) | 匹配细胞条形码并依据支持数纠错。 |
| [solo/barcode.hpp](solo/barcode.hpp) | `Barcodes` 定义条形码片段、匹配结果与白名单查找。 |
| [solo/cell_stats.cpp](solo/cell_stats.cpp) | 按细胞统计读段归属与质量。 |
| [solo/cell_stats.hpp](solo/cell_stats.hpp) | `CellStats` 按细胞累计读段标志和质量统计。 |
| [solo/cells.cpp](solo/cells.cpp) | 依据计数矩阵筛选细胞。 |
| [solo/cells.hpp](solo/cells.hpp) | `Selection` 保存细胞选择结果，供矩阵筛选使用。 |
| [solo/complex.cpp](solo/complex.cpp) | 提取复合条形码和 UMI。 |
| [solo/complex.hpp](solo/complex.hpp) | `ComplexBarcodes` 定义多段条形码和 UMI 的提取规则。 |
| [solo/config.hpp](solo/config.hpp) | 单细胞处理、特征和输出参数。 |
| [solo/junctions.cpp](solo/junctions.cpp) | 按细胞统计剪接位点。 |
| [solo/junctions.hpp](solo/junctions.hpp) | `JunctionCounter` 保存按细胞归类的剪接位点观察值。 |
| [solo/load_matrix.cpp](solo/load_matrix.cpp) | 读取已有矩阵供独立细胞过滤使用。 |
| [solo/matrix.cpp](solo/matrix.cpp) | 写出原始和筛选后的稀疏矩阵与汇总统计。 |
| [solo/matrix.hpp](solo/matrix.hpp) | `FeatureRows`、`FeatureStats` 定义稀疏矩阵行、特征统计和写出函数。 |
| [solo/matrix_rows.hpp](solo/matrix_rows.hpp) | 定义计数矩阵的行标签。 |
| [solo/multimappers.cpp](solo/multimappers.cpp) | 将有歧义的读段分配到多个基因。 |
| [solo/multimappers.hpp](solo/multimappers.hpp) | `MultiRead`、`MultiGenes` 描述多重比对读段及其候选基因。 |
| [solo/partition.hpp](solo/partition.hpp) | 按分区保存数据，在内存受限时使用临时文件。 |
| [solo/processor.cpp](solo/processor.cpp) | 分配特征、解析条形码并按细胞分区并行计数。 |
| [solo/processor.hpp](solo/processor.hpp) | `Processor` 接收各线程的观察值，完成分区计数和结果写出。 |
| [solo/read_tags.cpp](solo/read_tags.cpp) | 按片段序号记录校正后的条形码与 UMI 标签。 |
| [solo/read_tags.hpp](solo/read_tags.hpp) | `ReadTags` 按片段序号查找校正后的条形码与 UMI。 |
| [solo/smartseq.cpp](solo/smartseq.cpp) | 对 SmartSeq 读段分组并统计特征。 |
| [solo/smartseq.hpp](solo/smartseq.hpp) | `SmartSeq` 定义位置命中与按位置计数的操作。 |
| [solo/transcript_3p.cpp](solo/transcript_3p.cpp) | 按细胞群统计转录本 3′ 端计数。 |
| [solo/transcript_3p.hpp](solo/transcript_3p.hpp) | `Transcript3p` 按细胞群收集转录本末端的观察值。 |
| [solo/umi.cpp](solo/umi.cpp) | 合并重复分子并校正 UMI。 |
| [solo/umi.hpp](solo/umi.hpp) | `Molecule`、`UmiCorrections` 定义分子、UMI 纠错关系和计数列。 |
| [solo/velocity.cpp](solo/velocity.cpp) | 按剪接状态统计分子数，生成三类 RNA velocity 矩阵。 |
| [solo/velocity.hpp](solo/velocity.hpp) | `Velocity` 按细胞收集观察值，对应 `spliced`、`unspliced` 和 `ambiguous` 三类输出。 |

## splice_junction

| 文件 | 职责 |
| --- | --- |
| [splice_junction/config.hpp](splice_junction/config.hpp) | 剪接位点输出参数。 |
| [splice_junction/interface.hpp](splice_junction/interface.hpp) | 剪接位点观测、累加与归并接口。 |
| [splice_junction/star_junction.cpp](splice_junction/star_junction.cpp) | 与 STAR 一致的剪接位点收集及输出过滤。 |
| [splice_junction/star_junction.hpp](splice_junction/star_junction.hpp) | 与 STAR 一致的剪接位点收集及输出过滤。 |
| [splice_junction/table_writer.cpp](splice_junction/table_writer.cpp) | 将已接受的剪接位点转换为染色体坐标并编码最终 SJ 表。 |
| [splice_junction/table_writer.hpp](splice_junction/table_writer.hpp) | 声明将最终剪接归并结果编码为九列 SJ.out.tab 的函数。 |

## statistics

| 文件 | 职责 |
| --- | --- |
| [statistics/interface.hpp](statistics/interface.hpp) | 统计增量、直方图与最终日志接口。 |
| [statistics/star_statistics.cpp](statistics/star_statistics.cpp) | 与 STAR 一致的统计归并及最终日志格式。 |

## stitching

| 文件 | 职责 |
| --- | --- |
| [stitching/blocks_overlap.cpp](stitching/blocks_overlap.cpp) | 按共同对角线计算两条转录本比对共享的碱基数。 |
| [stitching/candidate.hpp](stitching/candidate.hpp) | 比对候选与转录本值类型。 |
| [stitching/config.hpp](stitching/config.hpp) | 定义空缺、剪接、末端延伸参数和单端共线种子的连接选项。 |
| [stitching/extend_alignment.cpp](stitching/extend_alignment.cpp) | 与 STAR 一致的比对块延伸。 |
| [stitching/junction_filter.hpp](stitching/junction_filter.hpp) | 用位图筛选候选剪接位点和起点区域，再精确查询注释表。 |
| [stitching/krinon_bound.cpp](stitching/krinon_bound.cpp) | 根据读段覆盖范围、两端可延伸长度和注释剪接点的加分，计算窗口得分上界。 |
| [stitching/krinon_state.hpp](stitching/krinon_state.hpp) | 保存拼接路径历史、图中各状态的标签、剪接点过滤信息和已缓存的连接结果。 |
| [stitching/krinon_stitch.cpp](stitching/krinon_stitch.cpp) | 窗口容量检查、直接枚举、建图、路径搜索和候选保留。 |
| [stitching/krinon_stitch.hpp](stitching/krinon_stitch.hpp) | 独立单双端 DP 工厂接口。 |
| [stitching/krinon_transition.cpp](stitching/krinon_transition.cpp) | 检查种子连接条件，为空缺和剪接位点打分，并延伸比对两端。 |
| [stitching/paired_interface.hpp](stitching/paired_interface.hpp) | 独立于流水线组装的双端联合拼接内核接口。 |
| [stitching/paired_stitch.hpp](stitching/paired_stitch.hpp) | 双端 STAR 拼接适配器工厂。 |
| [stitching/score.hpp](stitching/score.hpp) | 比对打分参数。 |
| [stitching/single_interface.hpp](stitching/single_interface.hpp) | 独立于流水线组装的单端拼接内核接口。 |
| [stitching/single_stitch.hpp](stitching/single_stitch.hpp) | 单端 STAR 拼接适配器工厂。 |
| [stitching/star_stitch.cpp](stitching/star_stitch.cpp) | 共用 STAR 工作区，适配单端和双端参数并将结果转为候选比对。 |
| [stitching/stitch_detail.hpp](stitching/stitch_detail.hpp) | 递归拼接的私有状态与常量。 |
| [stitching/stitch_segments.cpp](stitching/stitch_segments.cpp) | 计算种子之间的插入、缺失、内含子和双端间隔得分。 |
| [stitching/stitch_window.cpp](stitching/stitch_window.cpp) | 递归探索每个种子的两条分支，在叶节点检查并保留符合条件的转录本比对。 |

## tests

| 文件 | 职责 |
| --- | --- |
| [tests/CMakeLists.txt](tests/CMakeLists.txt) | 注册默认单元和集成测试及可选的 STAR 差分测试。 |
| [tests/architecture/check_architecture.py](tests/architecture/check_architecture.py) | 检查相对 include、模块依赖、头文件独立编译及单双端/窗口边界。 |
| [tests/common/sha256_correctness.cpp](tests/common/sha256_correctness.cpp) | SHA-256 已知答案与流式测试，覆盖硬件加速和可移植后端。 |
| [tests/fixtures/seed_edge_reads.fastq](tests/fixtures/seed_edge_reads.fastq) | 覆盖种子搜索边界条件的 FASTQ。 |
| [tests/fixtures/star_rank_probe.fa](tests/fixtures/star_rank_probe.fa) | 后缀秩测试用的小型 FASTA 与 GTF 数据。 |
| [tests/fixtures/star_rank_probe.gtf](tests/fixtures/star_rank_probe.gtf) | 后缀秩测试用的小型 FASTA 与 GTF 数据。 |
| [tests/fixtures/unmapped_read.fastq](tests/fixtures/unmapped_read.fastq) | 用于验证输出记录带有 SAM 标志 `0x4` 的 FASTQ 样例。 |
| [tests/index/genome_generate_smoke.cpp](tests/index/genome_generate_smoke.cpp) | 检查参考与索引生成及重载。 |
| [tests/index/layer.cpp](tests/index/layer.cpp) | 检查前缀分组和行编码。 |
| [tests/index/packed_suffix_array.cpp](tests/index/packed_suffix_array.cpp) | 检查压缩位模式、覆盖写入、映射所有权及各起点的顺序读取，覆盖短尾部和填充 `0xa5` 的保护字节。 |
| [tests/index/sais_correctness.cpp](tests/index/sais_correctness.cpp) | 用参考排序器检查 SA-IS 输出。 |
| [tests/index/seed_index_builder.cpp](tests/index/seed_index_builder.cpp) | 检查搜索索引布局的构建与查询。 |
| [tests/index/star_rank.cpp](tests/index/star_rank.cpp) | 用独立的终止字符串排序检查长重复片段及有限长度比较的秩。 |
| [tests/integration/bam_output.py](tests/integration/bam_output.py) | 验证 BAM 编码、排序和输出限制。 |
| [tests/integration/bam_processing.py](tests/integration/bam_processing.py) | 验证重复标记与信号轨道。 |
| [tests/integration/check_stage_timing_equivalence.py](tests/integration/check_stage_timing_equivalence.py) | 核对常规运行和逐阶段计时运行的比对输出一致性。 |
| [tests/integration/chimeric.py](tests/integration/chimeric.py) | 验证嵌合检测和记录输出。 |
| [tests/integration/compare_genome_generate.py](tests/integration/compare_genome_generate.py) | 比较基因组字节和注释生成表。 |
| [tests/integration/compare_index.cpp](tests/integration/compare_index.cpp) | 比较 STAR 与 Krinon 的 SA 秩及前缀区间。 |
| [tests/integration/compare_paired_stitch.py](tests/integration/compare_paired_stitch.py) | 比较双端拼接追踪。 |
| [tests/integration/compare_sam.py](tests/integration/compare_sam.py) | 比较完整 SAM 记录及指定头信息。 |
| [tests/integration/parameters.py](tests/integration/parameters.py) | 验证参数优先级、输出流和坐标转换。 |
| [tests/integration/quantification.py](tests/integration/quantification.py) | 验证基因、转录本、条形码、UMI 和矩阵输出。 |
| [tests/integration/run_genome_generate_diff.py](tests/integration/run_genome_generate_diff.py) | 构建两套索引并完整差分对拍。 |
| [tests/integration/run_pe_window_diff.py](tests/integration/run_pe_window_diff.py) | 与 STAR 比较双端种子窗口拼接链。 |
| [tests/integration/run_seed_diff.py](tests/integration/run_seed_diff.py) | 比较 STAR 与 Krinon 种子搜索追踪。 |
| [tests/integration/run_seed_edge_diff.py](tests/integration/run_seed_edge_diff.py) | 在短 read 与边界输入上进行种子对拍。 |
| [tests/integration/run_stitch_diff.py](tests/integration/run_stitch_diff.py) | 用 STAR 运行窗口对拍单端拼接。 |
| [tests/integration/run_stitch_edge_diff.py](tests/integration/run_stitch_edge_diff.py) | 在带注释边界输入上进行拼接对拍。 |
| [tests/integration/run_window_chain_diff.py](tests/integration/run_window_chain_diff.py) | 比较种子、窗口及拼接阶段。 |
| [tests/integration/single_defaults.py](tests/integration/single_defaults.py) | 检查两个单端入口、基础索引、扩展损坏时的行为、显式参数覆盖及双端默认配置。 |
| [tests/integration/star_cli.py](tests/integration/star_cli.py) | 验证单端、双端、多文件输入、输出顺序和分阶段计时。 |
| [tests/integration/test_fragment_comparison.py](tests/integration/test_fragment_comparison.py) | 片段比较、重复次数及 FASTQ 身份回归测试。 |
| [tests/integration/test_primary_comparison.py](tests/integration/test_primary_comparison.py) | 主比对比较字段契约测试。 |
| [tests/integration/test_sam_multiset.py](tests/integration/test_sam_multiset.py) | 检查 SAM 多重集比较，覆盖头部、重复次数、标签变化、格式错误的记录和临时文件清理。 |
| [tests/integration/test_stitch_explanations.py](tests/integration/test_stitch_explanations.py) | 候选保留归因及精确消融回放检查。 |
| [tests/integration/twopass.py](tests/integration/twopass.py) | 验证运行时插入、BySJout 和参考坐标转换。 |
| [tests/output/concurrent_sink.cpp](tests/output/concurrent_sink.cpp) | 并发文件区间写入、fragment 邻接及输出故障测试。 |
| [tests/pipeline/merged_score.cpp](tests/pipeline/merged_score.cpp) | 验证双端重叠修正和重新评分。 |
| [tests/pipeline/pe_link_smoke.cpp](tests/pipeline/pe_link_smoke.cpp) | 检查双端库独立链接。 |
| [tests/pipeline/se_link_smoke.cpp](tests/pipeline/se_link_smoke.cpp) | 检查单端库独立链接。 |
| [tests/pipeline/selection_memo.cpp](tests/pipeline/selection_memo.cpp) | 测试缓存键冲突、淘汰、并发访问和重复读段复用结果时的输出。 |
| [tests/profiling/stage_progress_smoke.cpp](tests/profiling/stage_progress_smoke.cpp) | 检查阶段计时间隔及最终行。 |
| [tests/reads/fastq_io_smoke.cpp](tests/reads/fastq_io_smoke.cpp) | 检查读入后端、EOF 与双端同步。 |
| [tests/reads/input_dispatch_smoke.cpp](tests/reads/input_dispatch_smoke.cpp) | 检查类型化输入批次分派。 |
| [tests/reads/io_faults.cpp](tests/reads/io_faults.cpp) | 注入系统调用中断、短读写、提前结束、EIO 和 ENOSPC，检查错误处理。 |
| [tests/reads/mapping_input_smoke.cpp](tests/reads/mapping_input_smoke.cpp) | 核对准备后的单双端读段类型以及准备前后的预算一致性。 |
| [tests/reads/parallel_fastq.cpp](tests/reads/parallel_fastq.cpp) | 检查并发 FASTQ 读取中的数据所有权、缓冲复用、读取上限、输入组和格式错误的记录。 |
| [tests/reads/parallel_stream.cpp](tests/reads/parallel_stream.cpp) | 验证并行流记录边界与异常路径。 |
| [tests/runtime/alignment_scheduler.cpp](tests/runtime/alignment_scheduler.cpp) | 并发/串行适配、有界在途批次、错误传播与取消唤醒测试。 |
| [tests/sam/single_projection.cpp](tests/sam/single_projection.cpp) | 检查 FASTQ 字符串所有权、可选剪接标签、标签顺序及反向/NoQS/FASTA 的 SAM 输出。 |
| [tests/seed_search/base_compare.cpp](tests/seed_search/base_compare.cpp) | 用 STAR 式标量循环核对四种方向、全部首个差异位置、碱基编码及保护区边界。 |
| [tests/seed_search/equivalence.hpp](tests/seed_search/equivalence.hpp) | 将各后缀区间和方向的种子命中统一投影到基因组坐标，核对命中结果。 |
| [tests/seed_search/index_rows.cpp](tests/seed_search/index_rows.cpp) | 验证采样行查找结果。 |
| [tests/seed_search/krinon_backends.cpp](tests/seed_search/krinon_backends.cpp) | 用穷举和随机输入核对种子和窗口结果，覆盖反向命中和重复搜索。 |
| [tests/seed_search/seed_binding_smoke.cpp](tests/seed_search/seed_binding_smoke.cpp) | 检查种子查找、游标与工作区绑定。 |
| [tests/seed_search/shared_suffix.cpp](tests/seed_search/shared_suffix.cpp) | 验证正反链共用序列的后缀比较。 |
| [tests/selection/primary.cpp](tests/selection/primary.cpp) | 验证并列顺序、主比对标记、随机数消耗和多重比对超限行为。 |
| [tests/solo/partition.cpp](tests/solo/partition.cpp) | 验证分区边界和临时文件往返读写。 |
| [tests/stitching/krinon_dp.cpp](tests/stitching/krinon_dp.cpp) | 以穷举拼接为对照，检查得分上界、剪枝、候选保留和工作区隔离。 |
| [tests/stitching/se_workspace.cpp](tests/stitching/se_workspace.cpp) | 验证单端工作区复用时的堆分配次数为零，并检查超出容量上限时的报错。 |
| [tests/stitching/transition_oracle.hpp](tests/stitching/transition_oracle.hpp) | 独立核对 STAR 转移和连续匹配段的评分，并检查图拓扑与分数明细。 |
| [tests/support/snapshot.hpp](tests/support/snapshot.hpp) | 定义诊断快照及重放数据类型，声明 `snapshotSeeds` 和 `compareSnapshots`。 |
| [tests/window/workspace_reuse.cpp](tests/window/workspace_reuse.cpp) | 测试窗口缓冲区复用、跨间隔合并、染色体边界、正反链处理和容量限制。 |

## third_party

| 文件 | 职责 |
| --- | --- |
| [third_party/libsais/libsais.LICENSE](third_party/libsais/libsais.LICENSE) | 上游 libsais 许可证，保持原始字节。 |
| [third_party/libsais/libsais.c](third_party/libsais/libsais.c) | 上游原版 libsais 32 位实现。 |
| [third_party/libsais/libsais.h](third_party/libsais/libsais.h) | 上游原版 libsais 32 位 C 接口。 |
| [third_party/libsais/libsais64.c](third_party/libsais/libsais64.c) | 上游原版 libsais 64 位实现。 |
| [third_party/libsais/libsais64.h](third_party/libsais/libsais64.h) | 上游原版 libsais 64 位 C 接口。 |
| [third_party/libsais/libsais_upstream.json](third_party/libsais/libsais_upstream.json) | 所带 libsais 的版本、来源地址及完整性哈希。 |

## tools

| 文件 | 职责 |
| --- | --- |
| [tools/CMakeLists.txt](tools/CMakeLists.txt) | 独立于测试套件构建索引扩展工具、结果比较工具和阶段追踪工具。 |
| [tools/benchmark/audit_io_migration.py](tools/benchmark/audit_io_migration.py) | 核对完整测试矩阵、加速比门槛、源码身份和清理结果。 |
| [tools/benchmark/benchmark_backend_matrix.py](tools/benchmark/benchmark_backend_matrix.py) | 后端、I/O 与线程组合对拍及耗时/RSS 记录。 |
| [tools/benchmark/benchmark_genome_generate.py](tools/benchmark/benchmark_genome_generate.py) | STAR 与 Krinon 索引生成基准。 |
| [tools/benchmark/benchmark_human_backends.py](tools/benchmark/benchmark_human_backends.py) | 人类评测的串行交替三轮运行、中位数、RSS 和独立正确性报告。 |
| [tools/benchmark/benchmark_io_migration.py](tools/benchmark/benchmark_io_migration.py) | 人类单双端单轮扩展效率、受控磁盘完整输出差分及本轮文件清理。 |
| [tools/benchmark/benchmark_packed_sa.py](tools/benchmark/benchmark_packed_sa.py) | 原始与压缩 SA 的种子搜索基准。 |
| [tools/benchmark/benchmark_se_sam.py](tools/benchmark/benchmark_se_sam.py) | 有序 SAM、SJ、统计和墙钟时间对拍。 |
| [tools/benchmark/benchmark_stage_timing.py](tools/benchmark/benchmark_stage_timing.py) | 阶段计时开销基准。 |
| [tools/benchmark/benchmark_stitch_stage_timing.py](tools/benchmark/benchmark_stitch_stage_timing.py) | 拼接重放计时开销基准。 |
| [tools/benchmark/compare_primary.py](tools/benchmark/compare_primary.py) | 流式主比对与 multimap SAM 差异比较。 |
| [tools/benchmark/compare_sam_fragments.cpp](tools/benchmark/compare_sam_fragments.cpp) | 按读段名或编号核对完整 SAM 记录，保留重复行。可按编号校验和抽取 FASTQ 读段。 |
| [tools/benchmark/explain_stitch_diff.py](tools/benchmark/explain_stitch_diff.py) | 结合得分、覆盖范围和连续比对的消融实验解释 SAM 片段差异。 |
| [tools/benchmark/extract_sam_body.cpp](tools/benchmark/extract_sam_body.cpp) | 流式分离 SAM 头与正文，并校验记录数。 |
| [tools/benchmark/report_io_migration.py](tools/benchmark/report_io_migration.py) | 用已记录的输入输出耗时、线程扩展效率、输出核对和清理结果生成英文 Markdown 报告。 |
| [tools/benchmark/sam_compare_streams.py](tools/benchmark/sam_compare_streams.py) | 完整 SAM 和主比对工具共用的 GNU 外部排序字节流。 |
| [tools/build_search_extension.cpp](tools/build_search_extension.cpp) | 搜索扩展构建工具。 |
| [tools/build_seed_index.cpp](tools/build_seed_index.cpp) | 构建新种子索引布局的命令入口。 |
| [tools/layer_row.hpp](tools/layer_row.hpp) | 编码分层前缀行。 |
| [tools/oracle/build_star_seed_oracle.py](tools/oracle/build_star_seed_oracle.py) | 构建临时 STAR 种子追踪基线。 |
| [tools/oracle/build_star_stitch_oracle.py](tools/oracle/build_star_stitch_oracle.py) | 构建临时 STAR 拼接追踪基线。 |
| [tools/seed_index_builder.cpp](tools/seed_index_builder.cpp) | 离线构建和发布种子搜索表。 |
| [tools/seed_index_builder.hpp](tools/seed_index_builder.hpp) | `Layout`、`build` 选择种子索引的布局并启动离线构建。 |
| [tools/seed_index_rows.hpp](tools/seed_index_rows.hpp) | 各线程独立构建采样行。 |
| [tools/trace/mapping_stage_profile.cpp](tools/trace/mapping_stage_profile.cpp) | 复用并行调度的单双端阶段及初始化计时、各 workspace 工作量与最慢 read/pair stitching 记录。 |
| [tools/trace/paired_stitch_trace.cpp](tools/trace/paired_stitch_trace.cpp) | 输出 Krinon 双端拼接追踪。 |
| [tools/trace/save_stitch_example.py](tools/trace/save_stitch_example.py) | 保存两版共用的输入窗口、STAR 和 Krinon 的拼接记录、STAR 的 SAM 输出及英文阅读说明。 |
| [tools/trace/se_sam_trace.cpp](tools/trace/se_sam_trace.cpp) | 输出 Krinon 单端 SAM 追踪。 |
| [tools/trace/seed_trace.cpp](tools/trace/seed_trace.cpp) | 输出 Krinon 种子搜索追踪。 |
| [tools/trace/stitch_trace.cpp](tools/trace/stitch_trace.cpp) | 输出 Krinon 单端拼接追踪。 |
| [tools/trace/window_trace.cpp](tools/trace/window_trace.cpp) | 输出 Krinon 种子窗口追踪。 |

## window

| 文件 | 职责 |
| --- | --- |
| [window/config.hpp](window/config.hpp) | 种子聚类与窗口参数。 |
| [window/interface.hpp](window/interface.hpp) | 窗口构建接口与工作区契约。 |
| [window/krinon_window.cpp](window/krinon_window.cpp) | 按种子顺序建窗，按需建立区间归属表，分配种子时复用建窗阶段已读出的命中。 |
| [window/krinon_window.hpp](window/krinon_window.hpp) | 可替换窗口实现工厂。 |
| [window/model.hpp](window/model.hpp) | 定义种子窗口与锚点。`WindowJunction` 使用 `UINT64_MAX`作为 STAR 的保留标记。 |
| [window/star_window.cpp](window/star_window.cpp) | 按 STAR 顺序用锚点建窗，扩展两侧边界并分配命中块。复用已有容量，保留原重叠判断。 |
| [window/star_window.hpp](window/star_window.hpp) | 与 STAR 一致的种子聚类及窗口构建。 |
