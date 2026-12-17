# 真实 DIA-NN 数据示例

这是一份人源细胞系实验的蛋白质组定量子集。它从 DIA-NN 蛋白质分组矩阵中取出对照组和处理组的 6 个样本，共 3 对匹配的生物学重复。将这 6 个样本中至少有 4 个有效定量值的蛋白质分组按 ID 排序后，等间距抽取 200 行。丰度值和蛋白质分组、基因标识来自原始定量导出表，样本列名已改成通用标签。

| 输入 | 示例内容 |
| --- | --- |
| `abundance.tsv` | 200 个蛋白质分组和 6 列测得的丰度 |
| `samples.tsv` | 对照组和处理组分别有 3 个样本，由 `pair_1` 到 `pair_3` 标记配对关系 |
| `contrasts.tsv` | 比较处理组和对照组，每个蛋白质分组至少需要 2 对有效定量值 |

在仓库根目录运行这条命令。安装 R 依赖的方法见 [仓库 README](../../README.md#quick-start)。

```sh
Rscript --vanilla run.R --matrix examples/real-dia-nn/abundance.tsv --samples examples/real-dia-nn/samples.tsv --contrasts examples/real-dia-nn/contrasts.tsv --out results/real-dia-nn
```

运行后可查看 `results/real-dia-nn/summary.tsv` 和 `results/real-dia-nn/contrasts/treatment_vs_control/volcano.pdf`。验证时共有 132 个蛋白质分组通过筛选并接受检验，默认阈值下得到 8 个上调和 15 个下调分组。这些数字对应示例子集和默认参数。
