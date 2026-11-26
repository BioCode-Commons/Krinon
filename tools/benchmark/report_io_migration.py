#!/usr/bin/env python3
"""Render the recorded IO migration measurements without extrapolation."""
import argparse
import json
from pathlib import Path


def render(work):
    source=work/'measurements/state.json'
    state=json.loads(source.read_text())
    rows=state['runs']
    def find(size,layout,engine,threads):
        return next((r for r in rows if (r['size'],r['layout'],r['engine'],r['threads'])==(size,layout,engine,threads) and r.get('exit')==0),None)
    labels={'baseline':'迁移前 Krinon','candidate':'迁移后 Krinon','nustar':'NuSTAR 对照副本'}
    lines=['# NuSTAR IO 与线程迁移验证','',
           f"状态：`{state.get('status','running')}`；当前步骤：`{state['current']}`。",'',
           'GRCh38 / GENCODE v50，SRR21781765，AMD EPYC 9634。'
           'Krinon 两版均显式使用全 Krinon seed/window/stitch；NuSTAR 使用自身算法。'
           '每配置一轮、串行运行，不清页缓存、不固定 CPU；千万子集测量前预读对应输入与索引。', '',
           '处理阶段墙钟包含输入准备、读取、比对、SAM 写入关闭和 SJ/统计收尾，'
           '排除参考/索引加载与释放。总进程墙钟和进程峰值 RSS 另列。'
           '排序、比较、预读、构建和清理均不计入测量。', '',
           'NuSTAR 对照来自独立源码副本：修复 worker 对局部 `parallel_input` 的悬空引用，'
           '并将处理阶段计时终点移至调度器返回、索引释放之前。'
           '原 NuSTAR 仓库未修改；精确补丁见 `nustar-measurement.patch`。', '',
           '正式测量前，新增回归发现并修复 STAR 风格 CLI 拒绝 `mmap` 兼容别名的问题。'
           '修复前的整轮子集结果保存在 `before-cli-alias-fix/`，不参与以下性能门槛判定。'
           '以下结果来自全部回归通过后重新冻结的最终版本，每配置重新测量一轮。', '',
           '## 千万子集：线程扩展效率','',
           'SE 使用前 10,000,000 条 R1，PE 使用对应的 10,000,000 对。'
           '两份子集已与全量文件对应前缀逐字节核对，SHA256 见 `subset-preflight.json`。', '',
           '| 输入 | 程序 | 线程 | 处理阶段秒 | 总进程秒 | 峰值 RSS GiB |',
           '| --- | --- | ---: | ---: | ---: | ---: |']
    for r in rows:
        if r['size']=='subset' and 'mapping_seconds' in r:
            lines.append(f"| {r['layout'].upper()} | {labels[r['engine']]} | {r['threads']} | {r['mapping_seconds']:.5f} | {r['wall_seconds']:.5f} | {r['rss_kib']/2**20:.3f} |")
    lines+=['','| 输入 | 迁移前 T1/T32 | 迁移后 T1/T32 | NuSTAR T1/T32 | 相对 NuSTAR | ≥95% |','| --- | ---: | ---: | ---: | ---: | --- |']
    gates=[]
    for layout in ('se','pe'):
        values={}
        for engine in labels:
            one,many=find('subset',layout,engine,1),find('subset',layout,engine,32)
            if one and many:values[engine]=one['mapping_seconds']/many['mapping_seconds']
        if len(values)==3:
            ratio=values['candidate']/values['nustar'];gates.append(ratio>=.95)
            lines.append(f"| {layout.upper()} | {values['baseline']:.3f} | {values['candidate']:.3f} | {values['nustar']:.3f} | {100*ratio:.2f}% | {'通过' if ratio>=.95 else '未通过'} |")
    if len(gates)<2:lines+=['','尚未获得完整 SE/PE 扩展效率结果，不能宣称达到性能门槛。']
    lines+=['','上述比值来自同一个千万子集。单轮测量不能证明统计显著性；没有挑选重复测量中的最快值。', '',
            '## 全量人类：仅 32 线程','',
            '完整输入为 535,736,296 条 R1／read pairs。本轮没有全量单线程测量。', '',
            '| 输入 | 程序 | 处理阶段秒 | 总进程秒 | 峰值 RSS GiB | SAM 记录数 |',
            '| --- | --- | ---: | ---: | ---: | ---: |']
    full=[r for r in rows if r['size']=='full' and 'mapping_seconds' in r]
    for r in full:
        lines.append(f"| {r['layout'].upper()} | {labels[r['engine']]} | {r['mapping_seconds']:.5f} | {r['wall_seconds']:.5f} | {r['rss_kib']/2**20:.3f} | {r.get('reported_records','待验证')} |")
    if len(full)<6:lines+=['','全量测试尚未完成；不以子集时间外推全量结果。']
    lines+=['','## 输出与模块验证','',
            '迁移前后使用 GNU sort 的有界外部排序，流式逐字节比较完整 SAM 记录多重集，'
            '保留重复记录和所有字段／标签，只忽略跨 read 顺序。@SQ、SJ 和全部非时间统计另行比较。'
            'NuSTAR 子集比较自身 1/32 线程输出；NuSTAR 全量仅做结构和记录数校验，'
            '未声称与 Krinon 算法输出完全一致。', '',
            '| 基线 | 待比较输出 | SAM／@SQ | SJ | 非时间统计差异 |',
            '| --- | --- | --- | --- | ---: |']
    for c in state['checks']:
        lines.append(f"| {c['left']} | {c['right']} | {'一致' if c['sam_equal'] and c['sq_equal'] else '不同'} | {'一致' if c['sj_equal'] else '不同'} | {len(c['statistics_differences'])} |")
    lines+=['', '算法模块与迁移前源码的逐字节核对见 `changed-source.json` 和 `source-before.json`。'
            'IO／调度／CLI 的候选源码摘要见 `candidate-source.json`；所有测量二进制摘要、'
            '输入与索引身份、命令、计时及退出状态见 `measurements/state.json`。', '',
            '最终回归含 SJ 观察顺序、多批次 profile/IO 别名、短 IO 与系统调用错误注入。'
            '实际通过情况见 `final-*-tests.log`、`io-faults-asan.log`、`io-faults-tsan.log`；'
            'ASan/UBSan 检查关闭 LSan。`sam-multiset-tests.log` 单独记录比较器的 6 项回归。']
    follow=work/'followup-state.json'
    if follow.exists():
        history=json.loads(follow.read_text())['steps']
        latest={x['name']:x for x in history}
        lines+=['']+[f"- `{x['name']}`：最后一次退出码 {x.get('exit','未执行/未通过')}。" for x in latest.values()]
        if len(latest)!=len(history):
            lines+=['','构建重试历史及失败日志仍保留在 `followup-state.json` 和 `*.failed.log`，上表列出每一步的最终状态。']
    remaining=list((work/'measurements').glob('*.Aligned.out.sam'))+list((work/'measurements').glob('*.body.zst'))+list((work/'measurements').glob('*.sort-tmp'))
    cleanup=state.get('cleanup',[])
    archived=work/'before-cli-alias-fix/measurements/state.json'
    archived_cleanup=json.loads(archived.read_text()).get('cleanup',[]) if archived.exists() else []
    lines+=['','## 大文件清理','',
            f"已记录删除 {len(cleanup)} 个生成文件，合计 {sum(x['bytes'] for x in cleanup)/2**30:.3f} GiB。"
            '排序临时目录在每次验证后移除。只删除本轮目录内的生成文件，保留原始 FASTQ、已有子集、参考、索引和历史实验。', '',
            f"当前仍在使用或待核对的 SAM／排序产物：{len(remaining)} 个。"]
    if archived_cleanup:
        lines += ['',f"修复前归档轮另已删除 {sum(x['bytes'] for x in archived_cleanup)/2**30:.3f} GiB 生成文件；未保留原始 SAM 或压缩正文。"]
    for p in remaining:lines.append(f'- `{p.relative_to(work)}`')
    artifacts=work/'artifact-cleanup.json'
    if artifacts.exists():
        cleanup_detail=json.loads(artifacts.read_text())
        removals=cleanup_detail['removed']
        lines+=['',f"另已删除本轮临时构建目录 {len(removals)} 个，共 {sum(x['bytes'] for x in removals)/2**20:.1f} MiB；构建配置、日志、源码快照和测量二进制保留。详见 `artifact-cleanup.json`。"]
        lines+=['',f"{len(cleanup_detail.get('compressed_evidence',[]))} 份全量 SJ 表已无损压缩为 `.SJ.out.tab.gz`，压缩后逐字节解压核对并删除未压缩副本；原始 SHA256、字节数和压缩大小见同一清理记录。本轮目录没有大于 10 MiB 的残留单文件。"]
    else:
        lines+=['', '构建与源码快照不计入上述 SAM 清理统计。最终完成前还需核对本轮目录中的残留大文件。']
    lines+=['',
            '复现：先执行 `benchmark_io_migration.py --phase subset`，再执行相同参数的 `--phase full`。'
            '命令行的精确目录与二进制来自状态文件，测试脚本快照保存在本目录。','']
    return '\n'.join(lines)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work',type=Path)
    args=parser.parse_args()
    work=args.work.resolve()
    report=work/'report.md';temporary=work/'report.tmp.md';temporary.write_text(render(work));temporary.replace(report)
    print(report)

if __name__=='__main__':main()
