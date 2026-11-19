# 理想读出布局与凸多边形响应接口 schema

本文件定义 S4-2a 的 `detector-layout-v1` 机器输出。它描述理想几何，不是实机可读掩码、
横向气体边界或 NvDEx-100 工程图验收。生成入口为
[`tools/make_layout.py`](../tools/make_layout.py)，几何实现为
[`geometry.py`](../geometry.py) 和 [`layout.py`](../layout.py)。

## 1. 顶层身份与单位

必需字段：

- `schema_version="detector-layout-v1"`、`layout_type`、`layout_id`；
- `status="IDEAL_GEOMETRY_NOT_VERIFIED_HARDWARE"`；
- `layout_config` 及 `layout_config_sha256`（配置原始文件字节的 SHA256）；
- `readable_mask`：`mask_id/status/synthetic/sha256/selection`；
- `units`：长度 mm、面积 mm²、角度 rad；
- `polygon_orientation="counter-clockwise strict convex"`；
- `shared_boundary_rule`、`outside_rule`；
- `cells` 和数值 `summary`。

`readable-mask-v1` 是独立、必需的 JSON 输入，绑定 `layout_config_sha256`。
`selection.mode="explicit"` 时必须逐一给出且仅给出全部 cell 的布尔值；
`selection.mode="all"` 也必须显式写在命名 mask 文件中。未知 mode、缺/多通道、非布尔值、
重复 JSON 键或配置哈希不匹配均拒绝。没有从 sensitive/veto 推导 readable 的默认路径。
本步两个 all-readable 文件均为 `IDEAL_TEST_NOT_VERIFIED_HARDWARE`，仅供理想 API 测试。

## 2. cell 字段与边界归属

所有 cell 至少包含：

| 字段 | 含义 |
| --- | --- |
| `cell_id` | 唯一、CSV-safe 身份；98 为原 channel，大面为轴向晶格坐标 |
| `center_mm` | 理想几何中心 |
| `vertices_mm` | 严格 CCW 凸多边形顶点，mm |
| `area_mm2` | 多边形面积，mm² |
| `readable` | 只来自显式 mask |

98 cell 另有 `channel,position,role,raw_center_mm,lattice_q,lattice_r`；
大面 cell 另有 `lattice_q,lattice_r,edge_clipped`。role 是原始档案标签，不是可读性。

单个凸多边形 σ=0 测试包含边界。多个 cell 的共享边/顶点采用
**包含边界的候选中 cell_id 字典序最小者唯一归属**，所以每点最多一个 owner；
无候选时 outside=1。点归属容差为 1e-9 mm，SAT 非重叠判定分离容差同为 1e-9 mm。
σ>0 时共享边测度为零。cell+outside 必须闭合到 1，不允许按 readable 重新归一化。

## 3. 98 理想几何

[`layout_98_ideal.json`](../config/layout_98_ideal.json) 固定原 CSV 的 SHA256。
读取并保留全部 98 行的 channel/position/raw x/y/role 和源顺序。
以 12 mm 最近邻节距、pointy-top/左右竖直边正六边形为理想 cell；其外接半径为
`12/sqrt(3)` mm、面积为 `12²*sqrt(3)/2=124.707658144959` mm²。

为消除原三位小数坐标造成的伪重叠，先按显式参考原点将坐标舍入到轴向晶格整数，
再整体平移使 sensitive 档案点的名义质心为零。raw 与 nominal 同时保存；
最大残差超过配置的 0.01 mm 会拒绝。该规则不是旧 7 mm 最近中心电荷归属脚本。

98 的 outside 是平面减去 cell union；**不是**已确认的横向气体边界。
实机 readable mask、边缘结构和小场笼横向气体边界均保持 OPEN。

## 4. 1200 mm 理想大面

[`layout_large_ideal.json`](../config/layout_large_ideal.json) 使用同一 12 mm 六边形无限铺排，
中心在原点，R=600 mm。圆形边界明确近似为**内接正 4096 边形**，顶点在 R 上；
每个候选六边形与该凸多边形求交，交为空则不存在 cell，非空交集可成为裁切凸 cell。

内接多边形面积 `A_N=N R² sin(2π/N)/2`，最大径向 sag 为 `R(1-cos(π/N))`。
cell 面积和必须等于该多边形面积；理想圆面积只用于报告近似误差。
裁切只会缩小原六边形，非相邻晶格中心距离大于两倍外接半径，不可能产生交叠；
因此对所有可能相交的晶格相邻对执行 SAT 即覆盖全部重叠风险，不声称做了全对穷举。
512/1024/2048/4096 边敏感性证明面积缺收和 sag 随边数加密收敛，但未把多边形误称为精确圆。
大面 outside 包括该理想活性多边形之外的所有点。输出不是已验证 NvDEx-100 工程图。

## 5. 高斯概率与下一步 response 接口

`ConvexPolygonCell` 可直接由 cell 的 `vertices_mm/readable` 构造。
`integrate_gaussian_convex(x_mm,y_mm,sigma_mm,cell)` 返回
`probability/estimated_error/evaluations/segments/method/tolerances`。
它把多边形和云中心转换为标准正态坐标，在各顶点横坐标区间积分
`φ(u)[Φ(v_upper(u))−Φ(v_lower(u))]`，使用 SciPy QUADPACK 自适应 Gauss–Kronrod。
默认 `relative_tolerance=1e-10`、`absolute_tolerance_scale=1e-12`；
绝对容差按密度×面积概率上界分配，远尾不使用普通固定绝对容差。
仅合并最多 32 ULP 的重复横坐标；中心严格在内且所有边距离大于 12σ 时，
使用各边半平面尾概率之并集上界，只有该上界远低于容差才返回 1。
σ=0 走上述唯一归属，不做中心近似。

`convex_layout_probabilities` 返回全部 cell 概率、outside、闭合残差和积分误差估计。
下一步 response 可复用 S4-1 的守恒分配、完整 primary 区域分母和配对 ENC，
但必须先独立审阅本接口。大面后续应按可证明的尾部上界限制候选 cell，
而不是无界地对全部单元做数十亿次积分；本步没有执行该生产优化或事件集成。
