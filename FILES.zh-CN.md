# 逐文件职责说明

[English](FILES.md)

共 251 个维护文件，下表逐一列出。生成的构建文件、Git 元数据和 Python 缓存不计入清单。

配置和数据类型跟随所属模块。仅有声明的契约明确标注，不能据此推断产品功能已经实现。

## 项目文件

| 文件 | 职责 |
| --- | --- |
| [.clangd](.clangd) | IDE 编译数据库位置及 C++20 语言模式。 |
| [.gitignore](.gitignore) | 排除构建产物、隐藏元数据和 Python 字节码缓存。 |
| [CMakeLists.txt](CMakeLists.txt) | 生产模块库依赖和命令目标；引入独立的测试、工具构建定义。 |
| [FILES.md](FILES.md) | 完整的英文逐文件职责说明。 |
| [FILES.zh-CN.md](FILES.zh-CN.md) | 完整的中文逐文件职责说明。 |

## common/ — 公共基础

坐标、错误/结果、阶段标记、工作区及二进制/哈希辅助。

| 文件 | 职责 |
| --- | --- |
| [common/backend_options.hpp](common/backend_options.hpp) | 参考和索引适配器共用的带版本后端参数约定。 |
| [common/binary.hpp](common/binary.hpp) | 二进制序列化辅助函数（接口与类型声明）。 |
| [common/compatibility_limits.hpp](common/compatibility_limits.hpp) | STAR 兼容性与容量限制（接口与类型声明）。 |
| [common/file_identity.cpp](common/file_identity.cpp) | 文件哈希与身份校验（实现）。 |
| [common/file_identity.hpp](common/file_identity.hpp) | 文件哈希与身份校验（接口与类型声明）。 |
| [common/sha256.cpp](common/sha256.cpp) | SHA-256 摘要计算（实现）。 |
| [common/sha256.hpp](common/sha256.hpp) | SHA-256 摘要计算（接口与类型声明）。 |
| [common/stage.hpp](common/stage.hpp) | 独立于具体阶段的算法终止标记及诊断值类型。 |
| [common/types.hpp](common/types.hpp) | 坐标、标识、结果与错误基础类型（接口与类型声明）。 |
| [common/unavailable.hpp](common/unavailable.hpp) | 未实现操作的显式错误辅助（接口与类型声明）。 |
| [common/workspace.hpp](common/workspace.hpp) | 内核和工作区身份、生命周期、内存预算约定；不依赖参考实现或运行层。 |

## reference/ — 参考序列

序列存储、元数据、逻辑视图、合成剪接序列及持久化。

| 文件 | 职责 |
| --- | --- |
| [reference/genome.cpp](reference/genome.cpp) | FASTA/参考持久化、构建身份记录，以及单缓冲加载和稳定的序列租约；加载不重新计算语义摘要。 |
| [reference/genome.hpp](reference/genome.hpp) | 不可变参考所有权；染色体及 SJ 视图共享一份带两端保护的连续序列。 |
| [reference/synthetic_junction.cpp](reference/synthetic_junction.cpp) | 构造合成剪接序列及填充，保持参考文件布局。 |
| [reference/synthetic_junction.hpp](reference/synthetic_junction.hpp) | 声明从已准备剪接条目构造合成 donor/acceptor 参考序列的函数。 |
| [reference/view.hpp](reference/view.hpp) | 参考序列视图、元数据与租约（接口与类型声明）。 |

## annotation/ — 注释

GTF 加载、注释模型、注释表及 SJDB 准备。

| 文件 | 职责 |
| --- | --- |
| [annotation/config.hpp](annotation/config.hpp) | GTF 与 SJDB 注释参数（接口与类型声明）。 |
| [annotation/gtf_loader.cpp](annotation/gtf_loader.cpp) | 解析 GTF 属性和外显子行、保留首次出现 ID，并推导有序剪接候选。 |
| [annotation/gtf_loader.hpp](annotation/gtf_loader.hpp) | 声明 GTF 注释目录加载和从外显子推导剪接候选的适配器。 |
| [annotation/junction_database.cpp](annotation/junction_database.cpp) | 计算剪接 motif 和重复位移、处理候选优先级、去重并生成 SJDB 条目。 |
| [annotation/junction_database.hpp](annotation/junction_database.hpp) | 声明剪接规范化与数据库准备；保留尚未实现的合成序列兼容适配声明。 |
| [annotation/model.hpp](annotation/model.hpp) | 基因、转录本、外显子及剪接注释类型（接口与类型声明）。 |
| [annotation/service.hpp](annotation/service.hpp) | 仅包含注释加载、注释表写出和剪接数据库准备接口。 |
| [annotation/table_writer.cpp](annotation/table_writer.cpp) | 按既有坐标及排序规则写出注释表、sjdbInfo 和 sjdbList 文件。 |
| [annotation/table_writer.hpp](annotation/table_writer.hpp) | 声明 STAR 兼容的基因、转录本、外显子、GTF 剪接及已准备 SJDB 表写出接口。 |

## index/ — 搜索索引

后缀构建/打包、前缀区间、物理布局及扩展。

| 文件 | 职责 |
| --- | --- |
| [index/backend.hpp](index/backend.hpp) | 与具体格式无关的搜索索引身份、能力、租约及构建/加载/更新后端接口。 |
| [index/extension.cpp](index/extension.cpp) | 可选索引扩展的绑定及身份校验（实现）。 |
| [index/extension.hpp](index/extension.hpp) | 可选索引扩展的绑定及身份校验（接口与类型声明）。 |
| [index/native_index.hpp](index/native_index.hpp) | 保留的 STAR 原生 SA、前缀表、合成序列布局约定；产品索引使用 SuffixArrayIndex。 |
| [index/mapped_index_file.hpp](index/mapped_index_file.hpp) | 预载只读索引映射及共享所有权，供核心 SA 与 Krinon 辅助索引表复用。 |
| [index/packed_suffix_array.cpp](index/packed_suffix_array.cpp) | 压缩构造、带可读尾部的映射视图、共享所有权及按 STAR 方式直接读写 packed entries。 |
| [index/packed_suffix_array.hpp](index/packed_suffix_array.hpp) | SA/SAi 低位优先压缩访问，33 bit 连续 reader 与区间起点预取；支持拥有型或只读映射存储。 |
| [index/physical_sequence.cpp](index/physical_sequence.cpp) | 后缀排序用的物理参考序列（实现）。 |
| [index/physical_sequence.hpp](index/physical_sequence.hpp) | 后缀排序用的物理参考序列（接口与类型声明）。 |
| [index/sais.cpp](index/sais.cpp) | SA-IS 后缀数组构建（实现）。 |
| [index/sais.hpp](index/sais.hpp) | SA-IS 后缀数组构建（接口与类型声明）。 |
| [index/star_rank.cpp](index/star_rank.cpp) | 与 STAR 一致的后缀秩归一化（实现）。 |
| [index/star_rank.hpp](index/star_rank.hpp) | 与 STAR 一致的后缀秩归一化（接口与类型声明）。 |
| [index/suffix_array.hpp](index/suffix_array.hpp) | 可替换后缀数组生成接口（接口与类型声明）。 |
| [index/star_prefix.cpp](index/star_prefix.cpp) | STAR 多级压缩 SAi 构造、直接加载及旧前缀区间的诊断适配。 |
| [index/suffix_array_index.cpp](index/suffix_array_index.cpp) | 构建/读取/保存 v4 索引，转换 v2/v3，预载并持有文件映射；加载不扫描 SHA 或逐项验证 SA/SAi。 |
| [index/suffix_array_index.hpp](index/suffix_array_index.hpp) | SA 索引/后端和 STAR 多级压缩前缀接口；旧区间展开仅供诊断。 |
| [index/wide_suffix_array.cpp](index/wide_suffix_array.cpp) | 内部 64 位 SA-IS 构建及 STAR 秩辅助实现，保留已有公共接口。 |
| [index/wide_suffix_array.hpp](index/wide_suffix_array.hpp) | 内部 64 位 SA-IS 构建及 STAR 秩辅助实现，保留已有公共接口。 |

## reads/ — 读段输入与准备

FASTQ 传输、类型化批次、read 几何及编码。

| 文件 | 职责 |
| --- | --- |
| [reads/dispatch.cpp](reads/dispatch.cpp) | 原始批次到单双端类型化批次的转换（实现）。 |
| [reads/fastq.cpp](reads/fastq.cpp) | NuSTAR 式有界 pread 分块、换行索引、并发领批和安全缓冲回收。 |
| [reads/fastq_prepare.cpp](reads/fastq_prepare.cpp) | 保持 read 名称处理、碱基编码、反向互补、双端 spacer 几何及错配预算规则。 |
| [reads/fastq_prepare.hpp](reads/fastq_prepare.hpp) | 默认单双端 FASTQ 预处理入口，与通用可配置准备接口分开。 |
| [reads/input_config.hpp](reads/input_config.hpp) | 输入布局、文件组与 read 数限制（接口与类型声明）。 |
| [reads/model.hpp](reads/model.hpp) | 原始及预处理后的比对 read 模型（接口与类型声明）。 |
| [reads/prepare.hpp](reads/prepare.hpp) | 通用可配置单双端批次准备抽象接口；当前产品使用 fastq_prepare.cpp。 |
| [reads/prepare_config.hpp](reads/prepare_config.hpp) | read 预处理参数（接口与类型声明）。 |
| [reads/raw.hpp](reads/raw.hpp) | 原始 FASTQ 批次与可替换读入接口（接口与类型声明）。 |

## seed_search/ — 种子搜索

搜索绑定、逻辑命中、命中交付及兼容适配。

| 文件 | 职责 |
| --- | --- |
| [seed_search/config.hpp](seed_search/config.hpp) | 种子搜索参数（接口与类型声明）。 |
| [seed_search/delivery.hpp](seed_search/delivery.hpp) | Seed/hit 交付契约、按需共享的 source lease、源限定句柄、拥有型 cursor；按完整 hit、block 或 anchor 坐标同步借用。 |
| [seed_search/interface.hpp](seed_search/interface.hpp) | 种子查找器与命中来源接口（接口与类型声明）。 |
| [seed_search/junction_projection.hpp](seed_search/junction_projection.hpp) | 保留的 STAR 合成命中拆分声明；共用产品命中投影实际在 sa_delivery.cpp 中实现。 |
| [seed_search/native_trace.hpp](seed_search/native_trace.hpp) | 可选的 STAR SA 秩种子追踪值类型，与索引和逻辑命中接口分开。 |
| [seed_search/plan.hpp](seed_search/plan.hpp) | 种子搜索绑定计划（接口与类型声明）。 |
| [seed_search/base_compare.hpp](seed_search/base_compare.hpp) | 仅供 STAR 唯一命中延伸使用的有界机器字比较，保持首个差异位置与反向基因组 N 判定。 |
| [seed_search/star_search.cpp](seed_search/star_search.cpp) | 现有 STAR 兼容多级 SAi/MMP 搜索和 seed 反向插入；绑定共用后缀交付设施。 |
| [seed_search/star_search.hpp](seed_search/star_search.hpp) | 与 STAR 一致的种子搜索（接口与类型声明）。 |

## window/ — 窗口构建

锚点选择及将种子聚类为候选窗口。

| 文件 | 职责 |
| --- | --- |
| [window/config.hpp](window/config.hpp) | 种子聚类与窗口参数（接口与类型声明）。 |
| [window/interface.hpp](window/interface.hpp) | 窗口构建接口与工作区契约（接口与类型声明）。 |
| [window/model.hpp](window/model.hpp) | 种子窗口与锚点数据类型；WindowJunction 用 STAR 的空值标记保存 junction。 |
| [window/star_window.cpp](window/star_window.cpp) | STAR 顺序的 anchor 建窗、flank 扩展、block 分配；复用窗口容量并保留重叠/容量判定。 |
| [window/star_window.hpp](window/star_window.hpp) | 与 STAR 一致的种子聚类及窗口构建（接口与类型声明）。 |

## stitching/ — 拼接

候选模型、单双端适配器及共用递归拼接内核。

| 文件 | 职责 |
| --- | --- |
| [stitching/blocks_overlap.cpp](stitching/blocks_overlap.cpp) | 相邻比对块的重叠处理（实现）。 |
| [stitching/candidate.hpp](stitching/candidate.hpp) | 比对候选与转录本值类型（接口与类型声明）。 |
| [stitching/config.hpp](stitching/config.hpp) | 拼接与 gap 参数（接口与类型声明）。 |
| [stitching/extend_alignment.cpp](stitching/extend_alignment.cpp) | 与 STAR 一致的比对块延伸（实现）。 |
| [stitching/paired_interface.hpp](stitching/paired_interface.hpp) | 独立于流水线组装的双端联合拼接内核接口。 |
| [stitching/paired_stitch.cpp](stitching/paired_stitch.cpp) | 将双端窗口及 mate 约束适配到共用拼接内核。 |
| [stitching/paired_stitch.hpp](stitching/paired_stitch.hpp) | 双端 STAR 拼接适配器工厂。 |
| [stitching/score.hpp](stitching/score.hpp) | 比对打分参数（接口与类型声明）。 |
| [stitching/single_interface.hpp](stitching/single_interface.hpp) | 独立于流水线组装的单端拼接内核接口。 |
| [stitching/single_stitch.cpp](stitching/single_stitch.cpp) | 将单端窗口及配置适配到共用拼接内核，并把转录本结果转换为候选。 |
| [stitching/single_stitch.hpp](stitching/single_stitch.hpp) | 单端 STAR 拼接适配器工厂。 |
| [stitching/stitch_detail.hpp](stitching/stitch_detail.hpp) | 递归拼接的私有状态与常量（接口与类型声明）。 |
| [stitching/stitch_segments.cpp](stitching/stitch_segments.cpp) | 按 gap、剪接和错配规则连接两个种子/比对片段；不是双端运行入口。 |
| [stitching/stitch_window.cpp](stitching/stitch_window.cpp) | 窗口内的递归拼接（实现）。 |

## selection/ — 比对选择

候选选择、主比对分配和 read 过滤。

| 文件 | 职责 |
| --- | --- |
| [selection/config.hpp](selection/config.hpp) | 候选选择与 read 过滤参数（接口与类型声明）。 |
| [selection/interface.hpp](selection/interface.hpp) | 单双端共用的比对选择接口（接口与类型声明）。 |
| [selection/model.hpp](selection/model.hpp) | 选择/过滤结果与私有随机数状态；随机状态快照和恢复函数仍仅有声明。 |
| [selection/star_select.cpp](selection/star_select.cpp) | 候选排序、多重比对选择与过滤（实现）。 |
| [selection/star_select.hpp](selection/star_select.hpp) | 候选排序、多重比对选择与过滤（接口与类型声明）。 |

## sam/ — SAM 投影与编码

记录类型、单双端投影、标签及文本序列化。

| 文件 | 职责 |
| --- | --- |
| [sam/config.hpp](sam/config.hpp) | SAM 输出参数（接口与类型声明）。 |
| [sam/encode.cpp](sam/encode.cpp) | 序列化 SAM 头、记录、有序可选字段及未比对 FASTX 数据。 |
| [sam/encode.hpp](sam/encode.hpp) | 编码后 fragment 值类型及 SAM 头/记录编码接口，不管理文件写入。 |
| [sam/model.hpp](sam/model.hpp) | SAM 投影输出的数据类型（接口与类型声明）。 |
| [sam/paired_projector.hpp](sam/paired_projector.hpp) | 双端 SAM 投影接口（接口与类型声明）。 |
| [sam/single_projector.hpp](sam/single_projector.hpp) | 单端 SAM 投影接口（接口与类型声明）。 |
| [sam/star_paired.cpp](sam/star_paired.cpp) | 与 STAR 一致的双端 SAM 投影（实现）。 |
| [sam/star_paired.hpp](sam/star_paired.hpp) | 与 STAR 一致的双端 SAM 投影（接口与类型声明）。 |
| [sam/star_single.cpp](sam/star_single.cpp) | 与 STAR 一致的单端 SAM 投影（实现）。 |
| [sam/star_single.hpp](sam/star_single.hpp) | 与 STAR 一致的单端 SAM 投影（接口与类型声明）。 |

## splice_junction/ — 观测剪接位点

收集、归并和过滤比对结果中的剪接位点，编码 SJ.out.tab。

| 文件 | 职责 |
| --- | --- |
| [splice_junction/config.hpp](splice_junction/config.hpp) | 剪接位点输出参数（接口与类型声明）。 |
| [splice_junction/interface.hpp](splice_junction/interface.hpp) | 剪接位点观测、累加与归并接口（接口与类型声明）。 |
| [splice_junction/star_junction.cpp](splice_junction/star_junction.cpp) | 与 STAR 一致的剪接位点收集及输出过滤（实现）。 |
| [splice_junction/star_junction.hpp](splice_junction/star_junction.hpp) | 与 STAR 一致的剪接位点收集及输出过滤（接口与类型声明）。 |
| [splice_junction/table_writer.cpp](splice_junction/table_writer.cpp) | 将已接受的剪接位点转换为染色体坐标并编码最终 SJ 表。 |
| [splice_junction/table_writer.hpp](splice_junction/table_writer.hpp) | 声明将最终剪接归并结果编码为九列 SJ.out.tab 的函数。 |

## statistics/ — 比对统计

逐 fragment 增量、归并及 STAR 最终统计格式。

| 文件 | 职责 |
| --- | --- |
| [statistics/interface.hpp](statistics/interface.hpp) | 统计增量、直方图与最终日志接口（接口与类型声明）。 |
| [statistics/star_statistics.cpp](statistics/star_statistics.cpp) | 与 STAR 一致的统计归并及最终日志格式（实现）。 |

## output/ — 输出传输

文件写入端生命周期及编码后批次写入。

| 文件 | 职责 |
| --- | --- |
| [output/file_sink.cpp](output/file_sink.cpp) | SAM 区间原子预留和并发 pwrite；最终 SJ/统计输出。 |
| [output/sink.hpp](output/sink.hpp) | 输出 sink 契约及可选 concurrentWrites 能力。 |

## pipeline/ — 流水线组装

公共 fragment 结果及独立的 single_end/paired_end 组装。

| 文件 | 职责 |
| --- | --- |
| [pipeline/effects.hpp](pipeline/effects.hpp) | 单条 read 的输出、剪接位点与统计结果（接口与类型声明）。 |
| [pipeline/paired_end/mapping_composition.cpp](pipeline/paired_end/mapping_composition.cpp) | 双端候选 mapper 的组装（实现）。 |
| [pipeline/paired_end/mapping_interface.hpp](pipeline/paired_end/mapping_interface.hpp) | 双端候选 mapper 接口与组装参数；使用拼接模块提供的内核接口。 |
| [pipeline/paired_end/overlap.hpp](pipeline/paired_end/overlap.hpp) | 可选双端合并、重比对和修正接口，只复用单端候选 mapper；当前未安装具体 refiner。 |
| [pipeline/paired_end/overlap_config.hpp](pipeline/paired_end/overlap_config.hpp) | 双端 read 重叠参数（接口与类型声明）。 |
| [pipeline/paired_end/overlap_state.hpp](pipeline/paired_end/overlap_state.hpp) | 重叠修正状态数据类型（接口与类型声明）。 |
| [pipeline/paired_end/pipeline.cpp](pipeline/paired_end/pipeline.cpp) | 双端比对、选择与投影流水线（实现）。 |
| [pipeline/paired_end/pipeline.hpp](pipeline/paired_end/pipeline.hpp) | 双端比对、选择与投影流水线（接口与类型声明）。 |
| [pipeline/paired_end/result.hpp](pipeline/paired_end/result.hpp) | 双端计算结果与追踪数据（接口与类型声明）。 |
| [pipeline/single_end/mapping_composition.cpp](pipeline/single_end/mapping_composition.cpp) | 单端候选 mapper 的组装（实现）。 |
| [pipeline/single_end/mapping_interface.hpp](pipeline/single_end/mapping_interface.hpp) | 单端候选 mapper 接口与组装参数；使用拼接模块提供的内核接口。 |
| [pipeline/single_end/pipeline.cpp](pipeline/single_end/pipeline.cpp) | 单端比对、选择与投影流水线（实现）。 |
| [pipeline/single_end/pipeline.hpp](pipeline/single_end/pipeline.hpp) | 单端比对、选择与投影流水线（接口与类型声明）。 |
| [pipeline/single_end/result.hpp](pipeline/single_end/result.hpp) | 单端计算结果与追踪数据（接口与类型声明）。 |

## runtime/ — 运行编排

运行参数配置、资源/服务组装、并行调度及报告。

| 文件 | 职责 |
| --- | --- |
| [runtime/backend_names.hpp](runtime/backend_names.hpp) | 运行计划使用的后端标识（接口与类型声明）。 |
| [runtime/commit.hpp](runtime/commit.hpp) | 保留的 worker 提交和去重契约；已实现的产品提交路径在 alignment_scheduler.cpp。 |
| [runtime/defaults.cpp](runtime/defaults.cpp) | 集中维护共用拼接、打分、种子、选择、过滤、SAM 默认参数及单双端差异。 |
| [runtime/defaults.hpp](runtime/defaults.hpp) | 声明产品路径使用的默认 STAR 兼容参数配置。 |
| [runtime/execution_config.hpp](runtime/execution_config.hpp) | 运行期执行参数（接口与类型声明）。 |
| [runtime/alignment_scheduler.cpp](runtime/alignment_scheduler.cpp) | 动态 worker 调度、批次完成即输出、按输入顺序归并 SJ 及取消。 |
| [runtime/alignment_scheduler.hpp](runtime/alignment_scheduler.hpp) | 并行比对入口和 worker 局部统计/SJ 归并。 |
| [runtime/paired_alignment.cpp](runtime/paired_alignment.cpp) | 产品双端组件组装及并行执行，使用双端预处理和联合 mapper。 |
| [runtime/paired_alignment.hpp](runtime/paired_alignment.hpp) | 双端 FASTQ 到 SAM 的运行选项、报告及入口函数。 |
| [runtime/paired_plan.hpp](runtime/paired_plan.hpp) | 双端运行计划（接口与类型声明）。 |
| [runtime/paired_runner.cpp](runtime/paired_runner.cpp) | 保留的通用双端 runner 占位实现，返回 unavailable；产品使用 paired_alignment.cpp。 |
| [runtime/paired_runner.hpp](runtime/paired_runner.hpp) | 保留的通用双端 runner 接口。 |
| [runtime/plan.hpp](runtime/plan.hpp) | 运行阶段计划数据类型（接口与类型声明）。 |
| [runtime/planner.cpp](runtime/planner.cpp) | 通用单遍运行规划占位实现；prepare 当前返回 unavailable。 |
| [runtime/planner.hpp](runtime/planner.hpp) | 通用单遍运行规划接口。 |
| [runtime/reference_service.cpp](runtime/reference_service.cpp) | 协调参考构建/加载、GTF/SJDB 准备、注释表写出和新参考版本发布。 |
| [runtime/reference_service.hpp](runtime/reference_service.hpp) | 参考构建、加载、注释应用请求及服务接口，组合参考与注释模块。 |
| [runtime/report.hpp](runtime/report.hpp) | 运行报告数据类型（接口与类型声明）。 |
| [runtime/resources.hpp](runtime/resources.hpp) | 管理参考、索引、种子计划、配置的共享生命周期，不引入完整单双端配置。 |
| [runtime/run_config.hpp](runtime/run_config.hpp) | 解析后的运行参数及来源（接口与类型声明）。 |
| [runtime/single_alignment.cpp](runtime/single_alignment.cpp) | 单端产品编排及 profiling；阶段路径与普通路径保持相同 chunk 语义，并提供精确 mapping 墙钟计时。 |
| [runtime/single_alignment.hpp](runtime/single_alignment.hpp) | 单端 FASTQ 到 SAM 的运行选项、报告及入口函数。 |
| [runtime/single_plan.hpp](runtime/single_plan.hpp) | 单端运行计划（接口与类型声明）。 |
| [runtime/single_runner.cpp](runtime/single_runner.cpp) | 保留的通用单端 runner 占位实现，返回 unavailable；产品使用 single_alignment.cpp。 |
| [runtime/single_runner.hpp](runtime/single_runner.hpp) | 保留的通用单端 runner 接口。 |

## cli/ — 命令行

命令分派、参数解析和错误展示。

| 文件 | 职责 |
| --- | --- |
| [cli/align_paired.cpp](cli/align_paired.cpp) | 双端 CLI 参数、仅运行时计时及结果报告。 |
| [cli/align_paired.hpp](cli/align_paired.hpp) | 双端比对命令行入口（接口与类型声明）。 |
| [cli/align_reads.cpp](cli/align_reads.cpp) | 解析 STAR 风格比对参数、输出前缀及 SE/PE 分流。 |
| [cli/align_reads.hpp](cli/align_reads.hpp) | STAR 风格比对入口声明。 |
| [cli/align_single.cpp](cli/align_single.cpp) | 单端 CLI 参数、阶段/仅运行时计时选项及结果报告。 |
| [cli/align_single.hpp](cli/align_single.hpp) | 单端比对命令行入口（接口与类型声明）。 |
| [cli/genome_generate.cpp](cli/genome_generate.cpp) | GenomeGenerate 及保留源目录的索引升级命令、校验和一致的构建清单。 |
| [cli/genome_generate.hpp](cli/genome_generate.hpp) | GenomeGenerate 命令行入口（接口与类型声明）。 |
| [cli/main.cpp](cli/main.cpp) | 主命令分派与帮助信息（实现）。 |

## profiling/ — 阶段计时

可选耗时及进度记录。

| 文件 | 职责 |
| --- | --- |
| [profiling/stage_progress.cpp](profiling/stage_progress.cpp) | 可选的定期阶段耗时汇报（实现）。 |
| [profiling/stage_progress.hpp](profiling/stage_progress.hpp) | 可选的定期阶段耗时汇报（接口与类型声明）。 |

## third_party/ — 第三方依赖

未修改的 libsais 源码、许可证及来源信息。

| 文件 | 职责 |
| --- | --- |
| [third_party/libsais/libsais.LICENSE](third_party/libsais/libsais.LICENSE) | 上游 libsais 许可证，保持原始字节。 |
| [third_party/libsais/libsais.c](third_party/libsais/libsais.c) | 未修改的上游 libsais 实现或公开 C 接口；32 位版本。 |
| [third_party/libsais/libsais.h](third_party/libsais/libsais.h) | 未修改的上游 libsais 实现或公开 C 接口；32 位版本。 |
| [third_party/libsais/libsais64.c](third_party/libsais/libsais64.c) | 未修改的上游 libsais 实现或公开 C 接口；64 位版本。 |
| [third_party/libsais/libsais64.h](third_party/libsais/libsais64.h) | 未修改的上游 libsais 实现或公开 C 接口；64 位版本。 |
| [third_party/libsais/libsais_upstream.json](third_party/libsais/libsais_upstream.json) | 所带 libsais 的版本、来源地址及完整性哈希。 |

## tests/ — 测试与数据

模块测试、集成对拍、架构检查及测试数据。

| 文件 | 职责 |
| --- | --- |
| [tests/CMakeLists.txt](tests/CMakeLists.txt) | 核心测试与可选 STAR 差分测试注册，由项目根构建文件引入。 |
| [tests/architecture/check_architecture.py](tests/architecture/check_architecture.py) | 检查相对 include、模块依赖、头文件独立编译及单双端/窗口边界。 |
| [tests/fixtures/seed_edge_reads.fastq](tests/fixtures/seed_edge_reads.fastq) | 覆盖种子搜索边界条件的 FASTQ。 |
| [tests/fixtures/star_rank_probe.fa](tests/fixtures/star_rank_probe.fa) | 后缀秩测试用的小型 FASTA 与 GTF 数据。 |
| [tests/fixtures/star_rank_probe.gtf](tests/fixtures/star_rank_probe.gtf) | 后缀秩测试用的小型 FASTA 与 GTF 数据。 |
| [tests/fixtures/unmapped_read.fastq](tests/fixtures/unmapped_read.fastq) | 预期无法比对的 FASTQ 测试数据。 |
| [tests/index/genome_generate_smoke.cpp](tests/index/genome_generate_smoke.cpp) | 检查参考与索引生成及重载。 |
| [tests/index/packed_suffix_array.cpp](tests/index/packed_suffix_array.cpp) | 压缩位模式、覆盖写入、映射所有权，以及连续 reader 的各起点、短尾部与非零 guard 测试。 |
| [tests/index/sais_correctness.cpp](tests/index/sais_correctness.cpp) | 用参考排序器检查 SA-IS 输出。 |
| [tests/index/star_rank.cpp](tests/index/star_rank.cpp) | 用独立的终止字符串排序检查长重复片段及有限长度比较的秩。 |
| [tests/integration/star_cli.py](tests/integration/star_cli.py) | 实际构建索引并测试 SE/PE 命令行、默认值、输出前缀和旧入口一致性；可选 STAR 对照。 |
| [tests/integration/check_stage_timing_equivalence.py](tests/integration/check_stage_timing_equivalence.py) | 检查计时不改变比对输出。 |
| [tests/integration/compare_genome_generate.py](tests/integration/compare_genome_generate.py) | 比较基因组字节和注释生成表。 |
| [tests/integration/compare_index.cpp](tests/integration/compare_index.cpp) | 比较 STAR 与 Krinon 的 SA 秩及前缀区间。 |
| [tests/integration/compare_paired_stitch.py](tests/integration/compare_paired_stitch.py) | 比较双端拼接追踪。 |
| [tests/integration/compare_sam.py](tests/integration/compare_sam.py) | 比较完整 SAM 记录及指定头信息。 |
| [tests/integration/run_genome_generate_diff.py](tests/integration/run_genome_generate_diff.py) | 构建两套索引并完整差分对拍。 |
| [tests/integration/run_pe_window_diff.py](tests/integration/run_pe_window_diff.py) | 与 STAR 比较双端种子窗口拼接链。 |
| [tests/integration/run_seed_diff.py](tests/integration/run_seed_diff.py) | 比较 STAR 与 Krinon 种子搜索追踪。 |
| [tests/integration/run_seed_edge_diff.py](tests/integration/run_seed_edge_diff.py) | 在短 read 与边界输入上进行种子对拍。 |
| [tests/integration/run_stitch_diff.py](tests/integration/run_stitch_diff.py) | 用 STAR 运行窗口对拍单端拼接。 |
| [tests/integration/run_stitch_edge_diff.py](tests/integration/run_stitch_edge_diff.py) | 在带注释边界输入上进行拼接对拍。 |
| [tests/integration/run_window_chain_diff.py](tests/integration/run_window_chain_diff.py) | 比较种子、窗口及拼接阶段。 |
| [tests/pipeline/pe_link_smoke.cpp](tests/pipeline/pe_link_smoke.cpp) | 检查双端库独立链接。 |
| [tests/pipeline/se_link_smoke.cpp](tests/pipeline/se_link_smoke.cpp) | 检查单端库独立链接。 |
| [tests/profiling/stage_progress_smoke.cpp](tests/profiling/stage_progress_smoke.cpp) | 检查阶段计时间隔及最终行。 |
| [tests/reads/fastq_io_smoke.cpp](tests/reads/fastq_io_smoke.cpp) | 检查读入后端、EOF 与双端同步。 |
| [tests/reads/input_dispatch_smoke.cpp](tests/reads/input_dispatch_smoke.cpp) | 检查类型化输入批次分派。 |
| [tests/reads/mapping_input_smoke.cpp](tests/reads/mapping_input_smoke.cpp) | 检查已准备 SE/PE read 的类型包装及继承预算保持不变。 |
| [tests/sam/single_projection.cpp](tests/sam/single_projection.cpp) | 检查 FASTQ 字符串所有权、可选剪接标签、标签顺序及反向/NoQS/FASTA 的 SAM 输出。 |
| [tests/seed_search/base_compare.cpp](tests/seed_search/base_compare.cpp) | 用 STAR 式标量循环核对四种方向、全部首个差异位置、碱基编码及保护区边界。 |
| [tests/seed_search/seed_binding_smoke.cpp](tests/seed_search/seed_binding_smoke.cpp) | 检查种子查找、游标与工作区绑定。 |
| [tests/common/sha256_correctness.cpp](tests/common/sha256_correctness.cpp) | SHA-256 已知答案与流式测试，覆盖硬件加速和可移植后端。 |
| [tests/runtime/alignment_scheduler.cpp](tests/runtime/alignment_scheduler.cpp) | 并发/串行适配、有界在途批次、错误传播与取消唤醒测试。 |
| [tests/integration/test_sam_multiset.py](tests/integration/test_sam_multiset.py) | 完整无序比较回归：头、重复次数、标签变化、非法记录及临时文件清理。 |
| [tests/reads/parallel_fastq.cpp](tests/reads/parallel_fastq.cpp) | 并发 FASTQ 所有权、缓冲回收、上限、输入组及非法记录测试。 |
| [tests/reads/io_faults.cpp](tests/reads/io_faults.cpp) | 系统调用中断、短读写、意外 EOF、EIO 与 ENOSPC 故障注入。 |
| [tests/output/concurrent_sink.cpp](tests/output/concurrent_sink.cpp) | 并发文件区间写入、fragment 邻接及输出故障测试。 |
| [tests/window/workspace_reuse.cpp](tests/window/workspace_reuse.cpp) | 窗口工作区复用回归测试：合并、侧翼、双链、提前结束、容量和失败路径。 |
| [tests/support/snapshot.hpp](tests/support/snapshot.hpp) | 诊断快照与重放值类型约定；snapshotSeeds/compareSnapshots 仍是未实现声明。 |

## tools/ — 开发工具

性能基准、追踪工具及隔离的 STAR 基线构建工具。

| 文件 | 职责 |
| --- | --- |
| [tools/CMakeLists.txt](tools/CMakeLists.txt) | 构建索引比较与阶段追踪程序，BUILD_TESTING 关闭时也可使用。 |
| [tools/benchmark/benchmark_genome_generate.py](tools/benchmark/benchmark_genome_generate.py) | STAR 与 Krinon 索引生成基准。 |
| [tools/benchmark/benchmark_packed_sa.py](tools/benchmark/benchmark_packed_sa.py) | 原始与压缩 SA 的种子搜索基准。 |
| [tools/benchmark/benchmark_se_sam.py](tools/benchmark/benchmark_se_sam.py) | 有序 SAM、SJ、统计和墙钟时间对拍。 |
| [tools/benchmark/sam_compare_streams.py](tools/benchmark/sam_compare_streams.py) | 完整 SAM 和主比对工具共用的 GNU 外部排序字节流。 |
| [tools/benchmark/benchmark_io_migration.py](tools/benchmark/benchmark_io_migration.py) | 人类单双端单轮扩展效率、受控磁盘完整输出差分及本轮文件清理。 |
| [tools/benchmark/extract_sam_body.cpp](tools/benchmark/extract_sam_body.cpp) | 流式分离 SAM 头与正文，并校验记录数。 |
| [tools/benchmark/report_io_migration.py](tools/benchmark/report_io_migration.py) | 从实测和差分记录生成迁移报告。 |
| [tools/benchmark/audit_io_migration.py](tools/benchmark/audit_io_migration.py) | 核对完整测试矩阵、加速比门槛、源码身份和清理结果。 |
| [tools/benchmark/benchmark_stage_timing.py](tools/benchmark/benchmark_stage_timing.py) | 阶段计时开销基准。 |
| [tools/benchmark/benchmark_stitch_stage_timing.py](tools/benchmark/benchmark_stitch_stage_timing.py) | 拼接重放计时开销基准。 |
| [tools/oracle/build_star_seed_oracle.py](tools/oracle/build_star_seed_oracle.py) | 构建临时 STAR 种子追踪基线。 |
| [tools/oracle/build_star_stitch_oracle.py](tools/oracle/build_star_stitch_oracle.py) | 构建临时 STAR 拼接追踪基线。 |
| [tools/trace/paired_stitch_trace.cpp](tools/trace/paired_stitch_trace.cpp) | 输出 Krinon 双端拼接追踪。 |
| [tools/trace/save_stitch_example.py](tools/trace/save_stitch_example.py) | 保存可读的千条 read STAR/Krinon 示例。 |
| [tools/trace/se_sam_trace.cpp](tools/trace/se_sam_trace.cpp) | 输出 Krinon 单端 SAM 追踪。 |
| [tools/trace/seed_trace.cpp](tools/trace/seed_trace.cpp) | 输出 Krinon 种子搜索追踪。 |
| [tools/trace/stitch_trace.cpp](tools/trace/stitch_trace.cpp) | 输出 Krinon 单端拼接追踪。 |
| [tools/trace/window_trace.cpp](tools/trace/window_trace.cpp) | 输出 Krinon 种子窗口追踪。 |

## docs/ — 验证文档

差分验证指南及追踪格式。

| 文件 | 职责 |
| --- | --- |
| [docs/VALIDATION.md](docs/VALIDATION.md) | STAR 运行数据获取与差分测试指南。 |
| [docs/stitch_trace_format.md](docs/stitch_trace_format.md) | 供人阅读的拼接追踪格式说明。 |
| [docs/SEED_SEARCH_DATA_STRUCTURE_PROPOSAL.zh-CN.md](docs/SEED_SEARCH_DATA_STRUCTURE_PROPOSAL.zh-CN.md) | 尚未应用的 seed search 数据结构建议、权衡与验证计划。 |
| [docs/STAR_FEATURE_GAP_ANALYSIS.zh-CN.md](docs/STAR_FEATURE_GAP_ANALYSIS.zh-CN.md) | 基于源码的 STAR 功能差距分析与实现优先级。 |
| [docs/STAR_IMPLEMENTATION_COST_AUDIT.zh-CN.md](docs/STAR_IMPLEMENTATION_COST_AUDIT.zh-CN.md) | 对照 STAR 有效源码分析额外时间、内存开销与迁移经验，区分已验证实现和未应用设计。 |
| [docs/PERFORMANCE_SUMMARY.zh-CN.md](docs/PERFORMANCE_SUMMARY.zh-CN.md) | 当前分阶段耗时、内存及相对 STAR 的窗口开销简述。 |
| [docs/COMMAND_LINE.zh-CN.md](docs/COMMAND_LINE.zh-CN.md) | STAR 参数对应、命令示例、默认值、旧入口兼容及支持范围。 |
| [docs/IO_THREADING.zh-CN.md](docs/IO_THREADING.zh-CN.md) | 当前 pread/worker/pwrite 模块边界、缓冲所有权、SJ 归并及错误生命周期。 |
| [docs/READ_ALIGNMENT_WALKTHROUGH.zh-CN.md](docs/READ_ALIGNMENT_WALKTHROUGH.zh-CN.md) | 结合具体代码说明 SE/PE read 比对全过程、算法、数据所有权、多线程有序提交及 profiler 计时范围。 |

## Krinon 后端新增文件

| 文件 | 职责 |
| --- | --- |
| [index/suffix_text.hpp](index/suffix_text.hpp) | 在共享参考上借用物理后缀视图。 |
| [index/krinon_extension.hpp](index/krinon_extension.hpp) | 压缩前缀、尾部采样和 LCP 扩展接口。 |
| [index/krinon_extension.cpp](index/krinon_extension.cpp) | 构建和持久化独立 Krinon 搜索扩展。 |
| [seed_search/sa_delivery.hpp](seed_search/sa_delivery.hpp) | 原生后缀种子记录及共用交付接口。 |
| [seed_search/sa_delivery.cpp](seed_search/sa_delivery.cpp) | 共用 occurrence 投影、独占 source 复用和 cursor 快照生命周期；连续 SA 读取与下一原生区间预取。 |
| [seed_search/krinon_search.hpp](seed_search/krinon_search.hpp) | 独立 Krinon 查询和 finder 绑定接口。 |
| [seed_search/krinon_search.cpp](seed_search/krinon_search.cpp) | 采样区间查询、精确 LCP 边界和有序种子调度。 |
| [window/krinon_window.hpp](window/krinon_window.hpp) | 可替换窗口实现工厂。 |
| [window/krinon_window.cpp](window/krinon_window.cpp) | 独立的有序窗口构建和 seed 分配。 |
| [runtime/mapping_backends.hpp](runtime/mapping_backends.hpp) | 逐阶段后端选择与装配接口。 |
| [runtime/mapping_backends.cpp](runtime/mapping_backends.cpp) | 绑定所选 seed/window，绑定独立单双端 stitching。 |
| [tools/build_search_extension.cpp](tools/build_search_extension.cpp) | 搜索扩展构建工具。 |
| [tools/benchmark/compare_primary.py](tools/benchmark/compare_primary.py) | 流式主比对与 multimap SAM 差异比较。 |
| [tools/benchmark/benchmark_backend_matrix.py](tools/benchmark/benchmark_backend_matrix.py) | 后端、I/O 与线程组合对拍及耗时/RSS 记录。 |
| [tools/benchmark/benchmark_human_backends.py](tools/benchmark/benchmark_human_backends.py) | 人类评测的串行交替三轮运行、中位数、RSS 和独立正确性报告。 |
| [tests/seed_search/krinon_backends.cpp](tests/seed_search/krinon_backends.cpp) | seed/window 穷举和随机差分测试。 |
| [tests/integration/test_primary_comparison.py](tests/integration/test_primary_comparison.py) | 主比对比较字段契约测试。 |
| [docs/KRINON_DP_DESIGN.zh-CN.md](docs/KRINON_DP_DESIGN.zh-CN.md) | DP 具体设计和用户确认记录。 |
| [docs/KRINON_PORT_STATUS.zh-CN.md](docs/KRINON_PORT_STATUS.zh-CN.md) | 移植能力、复现命令和未完成工作。 |
| [stitching/krinon_stitch.hpp](stitching/krinon_stitch.hpp) | 独立单双端 DP 工厂接口。 |
| [stitching/krinon_state.hpp](stitching/krinon_state.hpp) | 模块私有 seed 端口图、完整路径标签、共享历史和成功转移缓存。 |
| [stitching/krinon_transition.cpp](stitching/krinon_transition.cpp) | 上下文转移检查、成功图边、剪接评分及端延伸。 |
| [stitching/krinon_bound.cpp](stitching/krinon_bound.cpp) | Krinon DP 前的保守窗口得分上界：放宽的两端延伸、read 跨度与 SJ 奖励。 |
| [stitching/krinon_stitch.cpp](stitching/krinon_stitch.cpp) | 精确多标签 DAG 搜索、完整路径终检和考虑分数的候选保留。 |
| [tests/stitching/krinon_dp.cpp](tests/stitching/krinon_dp.cpp) | 图搜索穷举对照、上下文合并、mate 候选保留及工作区隔离测试。 |
| [tests/stitching/se_workspace.cpp](tests/stitching/se_workspace.cpp) | 验证 SE 内部工作区复用时零堆分配，以及容量不足时显式报错。 |
| [tools/trace/mapping_stage_profile.cpp](tools/trace/mapping_stage_profile.cpp) | 复用并行调度的单双端阶段及初始化计时、各 workspace 工作量与最慢 read/pair stitching 记录。 |
| [tests/stitching/transition_oracle.hpp](tests/stitching/transition_oracle.hpp) | 独立 STAR 转移及无 indel 评分 oracle；图拓扑和分数账本检查。 |
| [tools/benchmark/compare_sam_fragments.cpp](tools/benchmark/compare_sam_fragments.cpp) | 逐片段全字段 SAM 多重集精确比较；序号索引和 FASTQ 身份验证/提取。 |
| [tools/benchmark/explain_stitch_diff.py](tools/benchmark/explain_stitch_diff.py) | SAM 差异片段的得分/覆盖见证及无 indel 消融归因。 |
| [tests/integration/test_fragment_comparison.py](tests/integration/test_fragment_comparison.py) | 片段比较、重复次数及 FASTQ 身份回归测试。 |
| [tests/integration/test_stitch_explanations.py](tests/integration/test_stitch_explanations.py) | 候选保留归因及精确消融回放检查。 |

| seed_search/anchor_pair.hpp / .cpp | Two nonoverlapping raw-singleton anchors at one complete locus; natural reverse query cache reuse. |
| pipeline/single_end/anchor_pair.hpp / .cpp | Optional pair-certificate mapper, old single-seed finish and synchronous shadow visitor. |
| tests/pipeline/anchor_pair.cpp | Pair certificate, exact continuation/query reuse, both strands and actual two-mismatch secondary limitation. |
| tools/trace/anchor_pair_shadow.cpp | Fixed streaming shadow with separate reverse query cost and complete evidence. |
