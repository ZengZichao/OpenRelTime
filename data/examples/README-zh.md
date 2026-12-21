# 示例数据

**语言：中文** · [English](README.md)

本目录中的文件是**示例演算**，供教程与测试套件使用。它们是输入用的测试数据
（fixture），不是分析结果，也不是推荐给真实研究使用的设置。

## `example.nwk`

一棵 274 分类群哺乳动物时间树（7,370 个位点），由 R3F（Tao, Sharma, Tamura & Kumar
2025）再分发，原始出处为 dos Reis et al. 2012。它是金标准回归测试的回归输入。来
源与许可见 `data/PROVENANCE-zh.md`。测试与教程使用的外群是三个单孔目末端
`Ornithorhynchus_anatinus`、`Zaglossus_bruijni`、`Tachyglossus_aculeatus`。

## `example_calibrations.tsv` 与 `example_taxa.tsv`

**这两个文件只用于演示文件格式。** 它们说明 `key=value` 校正表与「末端 → 类群」分
类信息表如何排布；其中的*数值*不可当作建议的化石约束，也不可当作经过整理的分类系
统。

| 分类群集合 | 示意值 |
|---|---|
| `Homo_sapiens\|Pan_troglodytes` | 下限 6.0 / 上限 8.5 |
| `Elephas_maximus\|Loxodonta_africana` | 指数密度 `offset=60;mean=20` |
| `Dasypus_novemcinctus\|Choloepus_didactylus` | 下限 70.0 / 上限 105.0 |

三行分别覆盖解析器的硬边界、密度与宽硬边界分支。这些值彼此不可同时满足，且第二行
只有密度，因此在文档默认的 `method='bounds'` 下，该表会在解析阶段被拒绝并点名问题
行。在 `method='effective'` 下，求解可能产生负年龄或祖先—后代次序倒置；求解后的
校验会以 `ValueError` 拒绝该向量并点名问题节点。无论哪种方式，这个文件都是
**预期会失败的格式示意**，不是可直接运行的校正集；需要运行请使用
`example_calibrations_feasible.tsv`。

读入器（`openreltime.calibrate.parse_calibrations`）用严格的制表符分隔
`key=value` 解析器读取该文件，**没有注释语法**。因此以 `#` 开头的行会被当作数据行
解析，不是承载本提示的安全位置；提示写在本 README 中。正式分析时请提供真实、各自
有据的边界。

## `example_calibrations_feasible.tsv` —— 随包即可直接运行的那一份

这个文件是一份**示例演算**：四条硬边界、不含密度，且四条边界可以被同一个全局时间
因子同时满足。它能在文档默认的 `method='bounds'` 下运行：

```bash
openreltime calibrate -i data/examples/example.nwk \
    -c data/examples/example_calibrations_feasible.tsv \
    --outgroup "Ornithorhynchus_anatinus,Zaglossus_bruijni,Tachyglossus_aculeatus"
```

```python
cal = openreltime.calibrate(times, openreltime.parse_calibrations(
    "data/examples/example_calibrations_feasible.tsv"))          # method='bounds'
```

两种用法都给出 `time_factor = 371.60`，以及下面这些节点年龄，每条都严格落在自己的
边界内：

| 分类群集合 | 边界 | 校正年龄 |
|---|---|---|
| `Homo_sapiens\|Pan_troglodytes` | 5.0 – 8.0 | 5.59 |
| `Loxodonta_africana\|Elephas_maximus` | 2.0 – 4.0 | 2.70 |
| `Mus_musculus\|Rattus_norvegicus` | 12.0 – 18.0 | 14.76 |
| `Dasypus_novemcinctus\|Choloepus_didactylus` | 43.0 – 52.0 | 47.50 |

这些边界依然是示意性的软边界，不是整理过的化石校正集；它们是按「彼此自洽」选出的，
而不是按古生物学依据选出的。四个分类群集合里有三个是两个末端的集合，其 MRCA 之下还挂着近缘
类群（`Pan_paniscus`；其余 `Mus`/`Rattus` 物种；其余异关节类），所以读入时会打印
只告警的「不是完整单系群（complete clade）」提示，同时仍然指向正确的 MRCA——这是 MRCA
校正的正常行为，不是错误。