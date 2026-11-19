# S5 首批 core pilot：六类各 50 个实际 Geant4 事件

状态：**实际结果已完成，待独立 Kimi 审阅；ideal pilot，不是实机最终预测。**

证据根：`/home/wuwenjie/Data/gasTPC-energy-resolution/s5-core-pilot-65Feod/`。
最终分析：`analysis-final2/`。六类各 50 个事件均 COMPLETE，共 **300 个独立物理事件**，
没有失败点、宏观场力或新输运矩阵计算。运行和响应约定见
[`references/core-pilot.md`](../references/core-pilot.md)。

## 实际响应与守恒

采用已审 Ar 1 bar/200 V/cm NMAX100 点：vd=0.2819 cm/us、CT=1.887206、
CL=0.733480 mm/sqrt(cm)。宏观 G4 场关闭，场仅用于后处理输运。
实验室活性漂移 130 mm，大场笼 1600 mm；ideal 98/1200 mm、12 mm cell 和 ideal mask。
每个 surviving 电子仅抽一次读出面高斯位移，以最近中心和实际凸 cell 检查归属；
不再做全 cell 概率积分或候选裁减。ENC0/70 共用沉积、电子分配和预选掩码。

区域为完整 primary 的 99.99%，但使用无噪声实际电子计数作为 **MC qbar 代理**，
不是解析 qbar 积分；这是本 pilot 的明确近似。区域失败不归一化、不进入峰统计。
全部 300 事件的实际电荷守恒误差均为 0。40000 电子对照中，电子级抽样与 S4-1
multinomial 各类别均值在 6SE 内一致；总计 **42 项检查通过**。

## 分辨率、效率与 M

下表全部使用各自 OK 子样本计算宽度；Rσ=2.355σ/mean，RFWHM 为同一样本 KDE
数值半高宽/E_peak。逃逸、区域成功率和 M 不被这些宽度隐藏。

| 点 | OK/50 | 平均 Edep (keV) | 全能率 | M 均值 | Rσ ENC0/70 | RFWHM ENC0/70 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| A 实验室 α 5.486 MeV | 23 | 5485.961 | 100% | 31.30 | 0.2578% / 0.5698% | 0.3669% / 0.7705% |
| B 大场笼 α 5.486 MeV | 50 | 5486.000 | 100% | 274.38 | 0.2224% / 1.1741% | 0.2273% / 1.2608% |
| C 大场笼 e− 2457.8 keV | 3 | 191.457 | 0% | 415.67 | 162.56% / 256.99% | 152.36% / 225.93% |
| D 大场笼 e− 2997.9 keV | 8 | 195.726 | 0% | 366.75 | 134.03% / 161.78% | 82.53% / 88.31% |
| E 大场笼 Xe136 2β | 2 | 402.672 | 0% | 965.5 | 126.95% / 142.47% | 未定义（N<3） |
| F 大场笼 Se82 2β | 1 | 425.681 | 0% | 553 | 未定义（N<2） | 未定义（N<3） |

A 的 OK 子样本平均 Ehat0=5473.680 keV，B 为 5472.424 keV。
A/B 的 OK 子样本未选可读损失平均分别为 0.00663%/0.00964%。
C/D/E/F 的宽度只是少量区域可达事件的条件性诊断，不是稳定 Q 峰结果。
完整数值见 [`s5-core-pilot-summary.csv`](s5-core-pilot-summary.csv) 和
[`s5-core-pilot-results.json`](s5-core-pilot-results.json)。

## 关键物理结论与 alpha 门槛

单电子/双电子在大场笼 Ar 中由逃逸主导：平均沉积能量仅为
191.5/195.7/402.7/425.7 keV，平均逃逸比例约
92.21%/93.47%/83.62%/85.80%，全能率均为 0。
区域成功率分别只有 6%/16%/4%/2%。因此：

- C/D 的 ENC0 宽度已远高于 1%；E/F 同时存在 N 不足，无法定义稳定 FWHM。
- **本批不支持任何数值 alpha 门槛**；不能用仅改善 ENC 的方法补救零噪声逃逸和收集失败。
- 不选择 Q 附近事件、不用窄峰切割隐藏全样本效率，也不伪造外推数值。
  `conditional-map.png` 明确标记“no supported α threshold”。

大场笼 alpha 的 M 增大使 ENC70 宽度高于实验室 alpha，这是当前 ideal pilot 的直接响应结果；
50 事件的统计涨落和 KDE 选择仍需下一轮评估，不能当成最终系统误差。

## 图、证据与下一步

已生成六张实际能谱以及 `resolution-summary.png`、`channel-multiplicity.png`、
`conditional-map.png`，全部位于最终分析目录。

![ENC0/70 分辨率总图](s5-core-pilot-resolution.png)

![lab alpha 到大电子/Q 条件性对照](s5-core-pilot-conditional.png)

Git 保留关键总图、结果索引、脚本和本报告；
原始 steps/events、逐事件响应和全部图仅 Data。图 hash 见 `plot-hashes.json`，
输入/输出 hash 见各点 manifest。验证见
[`s5-core-pilot-validation.json`](s5-core-pilot-validation.json)。

**下一步建议：**先独立审阅本批真实沉积和低 beta 全能率。若扩展 500，应优先确认电子
横向逃逸几何/源模型与区域成功率，而不是增加 ENC 扫描或候选优化；同时报告全样本和
区域 OK 子样本。CT/CL ±1σ 敏感性可在同一沉积响应中配对进行。
实机 mask/横向边界、完整 12 点和完整生产 manifest 仍未覆盖，但不再阻塞此 ideal pilot。
