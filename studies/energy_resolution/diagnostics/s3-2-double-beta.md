# S3-2：双电子参考发生器与联合朝内条件化

状态：实现和聚焦验证完成，待独立 Kimi 审阅；不接 DECAY0，不做正式事件生产或输运点扩展。
S3-1 已 PASS，NMAX=100 已 PASS。

## 参考模型与数值方法

`DoubleBetaGenerator` 实现轻 Majorana 领先阶近似：

```text
T2=Q-T1; Ei=Ti+me; pi=sqrt(Ti*(Ti+2*me))
g(T1)=p1*E1*p2*E2*FC(Zd,E1)*FC(Zd,E2)
p(u|T1)=(1-beta1*beta2*u)/2, u=cos(theta12)
```

Xe136：Q=2457.8 keV、Zd=56；Se82：Q=2997.9 keV、Zd=36。
`FC_shape` 使用参考文档的 `p_hat^(2(gamma-1))*exp(pi*y)*|Gamma(gamma+i*y)|^2`，
省略核半径和能量无关前因子，仅用于归一化形状；FC 与 Fano 因子不同。
采用 Lanczos log-Gamma 计算 `log|Gamma(gamma+i*y)|^2`，没有新增依赖。

- 实轴 `y=0` 时与 `2*lgamma(gamma)` 对照，误差 <1e-10。
- p→0 时 `FC~1/p_hat`，所以 `p*E*FC→0`；只在零测度端点使用解析极限 0，
  不截去软电子。T=0/Q 的权重为 0，内部软能量保持有限。
- T1 用梯形数值 CDF 抽样，条件 u 用解析逆 CDF；b→0 用级数避免消减。
- CDF 2048 vs 4096 网格相对误差：Xe 9.5e-5、Se 6.5e-5；接受率积分相对差 <1e-3。
- β均值及接受权重使用相同梯形系数，另用接受权重 CDF 计算条件化 T1 均值/方差。

每个候选先抽 `(T1,u)` 和 4π 整体取向：第一方向球面均匀，第二方向固定 u 且相对方位均匀。
仅当 `d1_z>0 && d2_z>0` 接受，否则重抽完整候选，不反射、不独立重抽、不只旋转同一对、
不固定角平分线 +Z。接受函数独立使用 `A(theta)=(pi-theta)/(2pi)`，
`A(T)=1/4-beta1beta2/16`。

## 条件化前后统计（每核素 50000 个完整候选）

| 量 | Xe136 解析 | Xe136 MC | Se82 解析 | Se82 MC |
| --- | ---: | ---: | ---: | ---: |
| 接受率 | 0.197234 | 0.199180±0.001786 | 0.194913 | 0.197060±0.001779 |
| mean(beta1beta2) | 0.844256 | 0.844764 | 0.881386 | 0.881000（约） |
| T1 均值（keV） | 1228.900 | 1229.740 | 1498.950 | 1499.940 |
| 接受 T1 均值（keV） | 1228.900 | 1238.252 | 1498.950 | 1509.522 |
| T1 方差（keV²） | 365647.54 | 363418.44 | 496861.45 | 493794.63 |
| 接受 T1 方差（keV²） | 378432.97 | 380555.25 | 511892.58 | 516479.70 |
| u 均值（全部） | — | −0.282973 | — | −0.295293 |
| u 均值（接受） | — | −0.040138 | — | −0.056219 |
| d1_z 均值（全部） | — | 0.000394 | — | 0.000394 |
| d1_z 均值（接受） | — | 0.456325 | — | 0.453932 |
| d2_z 均值（接受） | — | 0.456424 | — | 0.453368 |

接受率均在 6 个 MC 标准误内。T1 均值受 T1↔T2 对称性影响可保持 Q/2，
但接受权重改变方差和分布形状；接受后的每条 z 边缘分布不再严格半球均匀，
不能声称条件化无偏。条件化前后 T1、u、方向、候选数和接受数均保存于
`s3-2-double-beta-distribution.json`。

## 条件角边界修正

独立审阅发现旧逆 CDF 在部分 betaProduct、uniform=0 或极小正值时产生略小于 -1 的 u。
现使用有理形式 `u=(4Y-2-b)/(1+sqrt(1+2b+b^2-4bY))`，避免小 b 和下尾近根相减。
精确 uniform=0/1 分别返回 -1/+1；仅对不超过 1e-12 的浮点越界钳制，
真正非法 uniform/betaProduct/非有限值仍拒绝。10 组 betaProduct 的端点、近尾连续性、
CDF 回代及非法值回归均通过，发生器检查总数为 **319932**，无新增事件。

## 生产入口与全部候选/primary 输出

新 `source_mode=bb0nu`，必须显式 `bb_isotope=Xe136|Se82` 和 `source_epsilon_mm`。
源位置复用 `DriftGeometry` 的 z_c+epsilon，两个 e− 共享顶点；T1+T2=Q。
`PrimaryGeneratorAction` 对完整拒绝候选重复抽整个 `(T1,u,整体取向)`，记录：

- `*_bb_candidates.csv`：`candidate_id,accepted,event_id,isotope,Q,T1,T2,u,d1,d2`。
  拒绝候选 event_id 为空；接受候选关联 Geant4 event ID。
- `*_primaries.csv`：每个接受事件的全部 primary 的 index、PDG、kinetic_keV、
  顶点、方向。events.csv 追加 `primary_count`，旧 edep/NIEL/Eion/surviving 列不变。
- ROOT 同样保留旧分支，并追加 `primaryCount/primaryPDG/primaryKinetic_keV/primaryDirX/Y/Z`；
  当前无 ROOT 运行环境，未做实机读回。

第二次 bb 生成后立即返回，避免旧模式通用末尾 `GeneratePrimaryVertex` 再添加第三粒子。

## 实际诊断事件

证据目录：`/home/wuwenjie/Data/gasTPC-energy-resolution/s3-2-double-beta-Vue5Ah/`。
仅 **2 个无场诊断事件**，不是 pilot。共 153 step，11 个完整候选，接受事件 2。
`bb_primaries.csv` 共 4 条记录（每事件 2 个 e−），均共享 `z=-98 mm`、PDG=11，
T1+T2 与 Q 一致（默认打印精度下总差 <0.01 keV）；方向点积与 u 一致。
候选 11 条中含全部拒绝历史，拒绝 event_id 为空，接受 ID 与 event 0/1 正确关联。
11 个候选的接受率 2/11 只作关联诊断，不替代大样本接受率。

`tests/check_energy_schema.py` 读回通过：primary_count=2、primary 文件数量/索引、
能量/方向、NIEL/Eion、drift 和旧字段全部通过。默认打印 norm 容差为 1e-6。

## 其它验证与限制

- `tests/test_double_beta_g4.cc` 16 项：G4 重放、异 seed、G4/电离流隔离、isotope/config 拒绝。
- 既有 35、50+111、420086 及 S3-1 的 400155+75 项回归通过。
- Geant4 11.4/GCC 13.3 parallel=2 构建链接成功；无正式事件生产。
- 不接 DECAY0，不含核反冲、辐射、屏蔽或更高阶修正；Q 名义舍入不是逐事件展宽。
- 未实现完整 manifest、真实源层/窗口、全体积源接受度或真实探测器验证。
