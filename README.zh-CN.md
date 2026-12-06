<div align="center">

# 在 tmol 中把局部静电分数追溯到单个原子

**Zhicheng Du** · **Lan Ma**<sup>†</sup>  
清华大学深圳国际研究生院 · <sup>†</sup>通讯作者

[English](README.md) · **简体中文** · [复核指南](docs/REPRODUCTION.md) · [BSD-3-Clause](LICENSE)

*两个残基交换了排名，哪一个原子解释了这次变化？*

</div>

在氧合肌红蛋白 1MBO 的沉积模型中，按与血红素的静电相互作用绝对值排序，Lys96 在 Phe138 之前。用 PDB-REDO 模型重新计算，两者顺序颠倒。块对总分能显示这次翻转；逐个读取血红素原子后可以看到，Lys96 有符号分数变化了 **+0.153，其中 +0.147 来自氧原子 O1A**。[两个模型的逐原子数值](evidence/1mbo-refinement.json)

<p align="center"><img src="docs/assets/1mbo.png" width="720" alt="肌红蛋白与血红素结构，Lys96 和 Phe138 的排序翻转，以及 O1A 对 Lys96 分数变化的贡献。"></p>

本项目基于 tmol 独立开发。输入结构中指定的原子和伙伴块后，工具检查沉积原子身份、判断块对总分能否唯一确定答案，并在 CPU 或 CUDA 上直接计算符合条件的静电项及其加权坐标导数。适用范围是结构准备完成、坐标固定时的非对角块、未加权静电项。[上游 tmol](https://github.com/RosettaCommons/tmol)

## 复算一个分数

在仓库根目录运行下面一行。Python 3.10 及以上即可，示例只用标准库，支持离线运行。

```bash
python3 tools/issue_report.py check examples/1MBN-O1D-A45.json
```

这个独立示例读的是 **1MBN 的血红素 O1D 与 A 链 Arg45**。输出中应有 `replay_passed: true`，参考分数约为 **−1.623126**。JSON 保存了此次查询的坐标、电荷、目标原子与梯度权重。也可以在浏览器中直接打开 `docs/index.html`，点 **Replay in browser** 复算并查看或下载报告。[示例输入](examples/1MBN-O1D-A45.json)

## 汇总以后，还能回答哪些问题？

| 问题 | 已测结构中的发现 | 复核依据 |
| --- | --- | --- |
| 块对净分数足以筛选前五名吗？ | 原始与报告蛋白两组共 23 个符合条件的案例，有 **10 个**漏掉了至少一个真实前五名；新增色素组 10 个符合条件的案例中有 **4 个**漏项。分别对正、负贡献求界，找回了全部已测前五名。 | [逐案例结果及排除记录](evidence/top5.csv) |
| 分数分解得更细，和实验响应就更一致吗？ | 在人 CRABP2（2FR3）的 15 个共同可测残基上，静电幅值与实验化学位移变化的 Spearman **ρ = −0.09**；同一批残基的空间接近度为 **ρ = 0.25**。 | [逐残基化学位移与两种指标](evidence/2fr3-shifts.csv) |

运行 `python3 tools/check_evidence.py` 可从记录重新计算这两项结果与首页图中的分数变化。[复核指南](docs/REPRODUCTION.md) 还说明了怎样在 34 个归档输入上分别运行筛选法和穷举法。

## 分析自己的结构

| 想做的事 | 入口 |
| --- | --- |
| 从 mmCIF 指定组分原子和伙伴残基 | [CPU/CUDA 安装与实例](docs/REPRODUCTION.md#read-a-new-structure) |
| 查看原生算子怎样累加分数和导数 | [CPU 内核](native/direct.cpp) · [CUDA 内核](native/direct.cu) · [Python 接口](tools/direct_readout.py) |
| 用双精度复查接近并列的分数 | [排序复核](docs/REPRODUCTION.md#review-close-scores) |
| 让维护者重现一个分数差异 | [问题报告模板](.github/ISSUE_TEMPLATE/local-score.md) · [回放或导出报告](tools/issue_report.py) |
| 在其他后端使用或开发 | [Jittor 与鲲鹏](ports/README.md) |

批量复核所需的结构、固定输入和原始测量在 GitHub Releases 的 v1.4.2 数据附件中，文件名、字节数与 SHA-256 见[附件清单](evidence/archive.json)。引用信息与上游归属见[引用记录](CITATION.cff)及[软件署名说明](NOTICE.txt)。
