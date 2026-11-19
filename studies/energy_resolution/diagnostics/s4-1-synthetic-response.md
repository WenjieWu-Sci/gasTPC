# S4-1：离线参数化扩散与 ENC 核心响应（合成矩形单元）

状态：**实现及合成验证完成，待独立 Kimi 审阅；不是 S4-1 阶段 PASS。**

## 范围与输入边界

本步只实现数学/统计核心和合成测试。没有读取或修改未闭合的
[`config/transport.json`](../config/transport.json)，没有使用 NMAX=100 数值作为物理输入，
没有真实 98 通道/大面布局、真实可读掩码、Geant4 新事件、DECAY0、正式生产或 S4-2。

[`transport.py`](../transport.py) 要求完整显式的 gas/P/T/E/vd/CT/CL/source_id，且
`TransportPoint.synthetic=True` 和响应调用的 `synthetic=True` 必须同时成立。
缺键、未知键、null/NaN/Inf、负 CT、负 drift 或未知气体均拒绝；不把缺扩散替换为 0。
测试值只标记为 synthetic，不是 Ar/Xe 已验证输运值。横向每个笛卡尔分量严格使用
`sigma=CT_mm_per_sqrt_cm*sqrt(drift_cm)`；CL/vd 不进入无限时间电荷积分，不制造时间窗损失。

[`response.py`](../response.py) 的 `ChargeCloud` 只接收 C++ 已生成的
`n_e_primary/n_e_surviving`、位置和 drift_cm。没有能量输入、W 换算或 Fano 抽样，
也不进行宏观逐电子漂移。attachment 损失为 primary−surviving；合成非零 attachment
仅用于账本反例，不代表改变 Ar/Xe 零 attachment 基线。

## 概率与守恒分配

- 仅支持经校验、不重叠且有唯一 CSV-safe ID 的矩形 cell；σ=0 时使用半开区间
  `[xmin,xmax) × [ymin,ymax)`。σ>0 时二维高斯概率为两个一维 CDF 区间概率之积。
  CDF 在远离中心的尾部使用 erfc 形式，避免右尾两个接近 1 的数相减。
- `cloud_probabilities` 返回各 cell 概率、读出面外概率及闭合残差；仅允许
  `1e-12` 浮点闭合容差，不归一化掩盖面外或不可读损失。非法 sigma、非有限概率、
  重叠/重复/退化 cell 均显式失败。
- `allocate_multinomial` 对包含 outside 的概率向量执行顺序条件二项分配，最后正权重
  类别接收剩余整数；每个输入 cloud 严格满足
  `sum(cell实际)+outside实际=n_e_surviving`。不把整个 step 的电荷一起随机平移。
- 合并类别、零权重和极端权重保持相同守恒边界。原始 30000 次抽样保存于 Data，
  精简聚合在 [`s4-1-synthetic-response-summary.csv`](s4-1-synthetic-response-summary.csv)。

## 逐事件区域、互斥账本与配对 ENC

每个 `SyntheticEvent` 独立计算 `qbar_i=sum_cloud(n_e_surviving*p_i)`。
`select_region` **只按可读 cell** 的 qbar 降序、同值按 cell_id 排序，取达到
`fraction*sum(n_e_primary)` 的最小前缀。接口常量为名义 99.99%，以及 99.9%/99.999%
敏感性；也可传入其它合法 `(0,1]` 比例作解析测试。全部可读 qbar 仍不足时返回
`REGION_UNATTAINABLE`，掩码为空、qhat0/qhat70=null，不归一化、不进入峰统计。
零 primary 返回 `ZERO_PRIMARY`，比例字段为 null。

实际电荷账本互斥为：所选可读 + 未选可读 + 不可读 + 面外 + attachment = primary。
不可读是 cell 分配的子集，不再计入 outside；区域截取损失与物理收集损失分开。
期望值和实际整数分别保存，并给出各自占完整 primary 的比例及闭合残差。

一次分配和一次真值掩码同时产生稀疏 `enc0_e/noise_e/enc70_e` 通道记录。
每个所选 cell、每事件只抽一次独立 `Normal(0,70^2)` e−；负值保留，
`qhat70=qhat0+noise_sum`，不按带噪声幅值重选。扩散和 ENC 使用不同 PCG64 流，
由 SHA256(domain,stream,root-seed,event-id) 派生每事件流；同一事件重放与事件列表顺序无关。

## 合成验证结果

实际解释器为 `/home/wuwenjie/nvdex-tpc-readout-analysis/.venv/bin/python`
（Python 3.12.3，NumPy 2.5.3）；SciPy 1.18.1 只作独立 CDF 参考，没有安装依赖。
[`tests/test_synthetic_response.py`](../../../tests/test_synthetic_response.py) 共 **109 项**
检查，统计样本数单列，不把逐样本循环冒充断言数。均值/方差/协方差采用 20 批标准误、
8SE 验收以控制多重统计比较；所有已记录统计量实际 `|z|<=2.880`。

- 矩形 CDF 对 SciPy 参考的最大绝对误差 **1.11e-16**；对称、平移、缩放、σ→0、
  半开边界和 8σ 尾部通过。cell+outside 闭合，非法输入拒绝。
- 30000 次、每次 N=40 的 multinomial：三类均值为
  8.012967/11.990633/19.996400（目标 8/12/20），方差为
  6.405879/8.445760/10.006321（目标 6.4/8.4/10）；协方差
  −2.422659/−6.023101（目标 −2.4/−6）。合并类别与直接两类别抽样一致。
- 区域分母、不可读排除、同值排序、不可达和零 primary 均通过；
  99.9%/99.99%/99.999% 的合成最小前缀分别为 **M=3/4/5**。
- 固定 M=2、16000 事件：噪声和均值 −2.112780 e−，方差 **10048.5195 e−²**，
  目标 0 和 `2*70²=9800`；分别位于 2.880/2.326 个分批标准误。
  两通道噪声协方差 78.8131 e−²（1.729SE，目标 0）。
- 等数量 M=1/M=2、共 32000 事件按批交错：变 M 噪声方差 **7472.2957 e−²**，
  目标 `E[M]*70²=7350`（1.966SE）。有 **10120** 个负带噪通道电荷原样保留。
- 同 seed 完整重放、事件顺序隔离、扩散/ENC 种子隔离通过；64 个整数输入事件的
  ENC0 电荷逐一保持原值，无第二次 W/Fano 随机化。所有实际互斥账本误差均为 0。

机器可读完整结果见
[`s4-1-synthetic-response-validation.json`](s4-1-synthetic-response-validation.json)。
最终证据目录为
`/home/wuwenjie/Data/gasTPC-energy-resolution/s4-1-synthetic-response-xD7nZb/`，
含 test.log、validation.json、summary.csv、multinomial-counts.npz、稀疏/事件响应 CSV、
回归日志和小测试输入；大样本不入 Git。

复现命令（必须使用新输出目录）：

```bash
PY=/home/wuwenjie/nvdex-tpc-readout-analysis/.venv/bin/python
RUN=$(mktemp -d /home/wuwenjie/Data/gasTPC-energy-resolution/s4-1-synthetic-response-XXXXXX)
PYTHONDONTWRITEBYTECODE=1 "$PY" tests/test_synthetic_response.py \
  --output-dir "$RUN" --mc-events 16000
```

## 既有回归与未实现项

无 C++ 源码改动。既有 319932 发生器、16 G4 配置/RNG、35 EOS/几何、50 气体配置、
111 种子、420086 事件电离、400155 S3-1 方向、75 S3-1 G4 检查全部通过；
复用已验收 S3-2 的两事件 CSV 做当前 schema 读回通过，G4 parallel=2 构建通过。
这些测试没有生成新 Geant4 事件。早期 S2e CSV 缺少后续 `primary_count`，未冒充当前
schema fixture；读回使用 S3-2 的现有文件，而不是重跑事件。

本步没有凸多边形/六边形积分、真实布局/掩码、真实 12 点输运、空间离散或物理 step
收敛样本、能量峰宽/外推、完整生产 manifest、阈值/波形/增益或实际重建。
S4-1 提交后立即停止，待独立 Kimi 审阅；不自动开始 S4-2、S5 或正式生产。
