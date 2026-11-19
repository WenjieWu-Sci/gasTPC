# S4-2a：真实 98 位置档案、理想大面布局与凸多边形高斯积分

状态：**实现及合成/几何验证完成，待独立 Kimi 审阅；不是实机几何或阶段 PASS。**

## 范围

读取了 `studies/alpha_array/config/array_98ch.csv`，保留 98 行身份、坐标、role 和源哈希。
没有修改原 CSV、S4-1 response/transport、未闭合 12 点或任何 C++ 源码；
没有运行新 Geant4 事件、物理生产、峰宽外推或 S4-2 后续事件集成。
实际环境仍为 Linux Python 3.12.3、NumPy 2.5.3、SciPy 1.18.1，未安装依赖。

新增 [`geometry.py`](../geometry.py)、[`layout.py`](../layout.py) 和
[`tools/make_layout.py`](../tools/make_layout.py)。机器接口见
[`references/layout.md`](../references/layout.md)；所有布局配置与 mask 都是显式 JSON，
没有默认实机 readable mask。

## 凸多边形积分方法与精度

采用标准正态缩放后的竖向截面：每个相邻顶点横坐标区间内，凸多边形上下边界是线性函数，
积分 `φ(u)[Φ(v_upper(u))−Φ(v_lower(u))]`，由 SciPy QUADPACK 自适应 Gauss–Kronrod 求值。
绝对容差按严格的密度×面积概率上界缩放，避免远尾被固定 epsabs 抹掉；
仅合并最多 32 ULP 的伪重复横坐标。极小 σ 的内部点使用可量化半平面尾界，
σ=0 使用确定点归属；不是简单中心近似。共享边/顶点由最小 cell_id 唯一所有。

[`tests/test_layout_geometry.py`](../../../tests/test_layout_geometry.py) 共 **56 项**检查：

- 与 S4-1 矩形解析 CDF 的最大绝对差 **3.33e-16**；六边形六次旋转最大差
  **2.22e-16**，平移/缩放差为 0；非法凸性、σ、重叠均拒绝。
- 自适应粗/细容差差为 0。独立二维中点网格 500/1000/2000 的概率为
  0.8061963627/0.8061959824/0.8061958873；相对自适应值 0.8061958556，
  最细差 **3.17e-8**，网格差随加密减小。
- 1000000 个独立标准正态 MC 样本给出 0.806023±0.0003954（1SE），
  与自适应值相差 **0.437SE**，在预设 4SE 内。
- 8σ 附近六边形概率 **8.9600866e-15**，左右反射一致，容差细化相对差为 0。
- σ=0 内部/外部/共享边/三 cell 共享顶点归属、远点 outside=1、cell+outside 闭合均通过。
- 98 全对 4753 对和大面晶格相邻 27462 对重新检查无正面积重叠；
  mask 哈希错误、缺通道、未知 role-derived 模式、重复键及源 CSV 哈希错误均拒绝。

完整数值见 [`s4-2a-layout-geometry-validation.json`](s4-2a-layout-geometry-validation.json)
和 [`s4-2a-layout-geometry-summary.csv`](s4-2a-layout-geometry-summary.csv)。

## 98 理想布局摘要

- **98 cells**，原角色 **49 sensitive + 49 veto**，顺序和 channel/position/raw x/y 全保留。
- 原始 CSV SHA256：`dbb3af3a6cd57e80116409f19af58326a25fa53da88a40d13f9b71c59852ad17`。
- 理想 12 mm 正六边形面积 124.707658144959 mm²，总面积 **12221.350498206 mm²**。
- 原始坐标先映射到整数轴向晶格，再整体归零 sensitive 名义质心；
  raw/nominal 最大残差 **0.000487552 mm**。这不使用旧 7 mm 最近中心归属。
- 命名 ideal 测试 mask 显式逐通道全 true，不能当作实机掩码；另一全 false 反例保持
  49/49 role 而 readable=0，证明两者独立。
- 完整布局 51723 bytes，SHA256
  `ee3d19191ac9d546537e4b33e518a727002cada1030c3efe10430648bdbaeded`。

**OPEN：**实机 readable mask、98 阵列边缘结构及小场笼横向气体边界。
当前 outside 仅定义为平面减去理想 cell union。

## 1200 mm 理想大面摘要

- R=600 mm、12 mm 节距，内接正 4096 边形裁切；**9271 cells**，
  其中 8851 个完整六边形、**420 个边缘裁切 cell**。
- cell 面积和 **1130972.911744032 mm²**，生成器相对内接多边形面积残差
  **2.40e-8 mm²**；独立面积公式复算残差 2.33e-10 mm²。
- 相对理想圆覆盖率 **0.999999607817**；内接多边形面积缺收
  **3.921828e-7**，最大径向 sag **0.000176482 mm**。
- 完整布局 3393073 bytes，SHA256
  `1d9f4237e673799594b0276533d8fa57b23616c119f1710bcfb6e831cace98a4`。
  大文件只在 Data，Git 保存哈希、配置、生成脚本和精简摘要。
- 512/1024/2048/4096 边的面积缺收依次为
  2.5099513e-5/6.2749137e-6/1.5687306e-6/3.9218282e-7，
  相邻缩减比 3.9999774/3.9999944/3.9999983，符合二阶收敛；这些点均为 9271 cells/420 edge。

这是理想全覆盖模型，**不是已验证 NvDEx-100 工程图**。本步只对一个代表边缘 cell
做积分边界检查，没有对全部大面执行事件概率积分。

## 证据、回归与下一步

最终证据根：`/home/wuwenjie/Data/gasTPC-energy-resolution/s4-2a-layout-geometry-3UGFcE/`。
含两份完整布局/summary、生成日志、`validation-final/validation.json`、
网格/MC/边界敏感性摘要及回归输出。复现入口：

```bash
PY=/home/wuwenjie/nvdex-tpc-readout-analysis/.venv/bin/python
export PYTHONDONTWRITEBYTECODE=1
"$PY" studies/energy_resolution/tools/make_layout.py \
  --config studies/energy_resolution/config/layout_98_ideal.json \
  --mask studies/energy_resolution/config/readable_mask_ideal_98_all.json \
  --output "$RUN/array98-layout.json" --summary-output "$RUN/array98-summary.json"
"$PY" studies/energy_resolution/tools/make_layout.py \
  --config studies/energy_resolution/config/layout_large_ideal.json \
  --mask studies/energy_resolution/config/readable_mask_ideal_large_all.json \
  --output "$RUN/large-layout.json" --summary-output "$RUN/large-summary.json"
"$PY" tests/test_layout_geometry.py \
  --array98-layout "$RUN/array98-layout.json" --large-layout "$RUN/large-layout.json" \
  --work-dir "$RUN/validation" --mc-samples 1000000
```

`RUN` 必须是新的 Data 目录；不会生成 Geant4 事件。

S4-1 109 项保持通过；既有 319932、16、35、50、111、420086、400155、75 项、
S3-2 当前 CSV 读回和 G4 parallel=2 构建通过，无新事件。
S4-1 `94ba912035d97c66f8ce812d338bf558112012a0` 已获独立 Kimi PASS：
`/home/wuwenjie/Data/gasTPC-energy-resolution/review-s4-1-94ba912-20261119/evidence/review-summary.json`。

下一步接口是带哈希的 `vertices_mm/center_mm/readable` cell、outside/边界规则和
带误差诊断的凸积分；仍需独立放行后才能接入 S4-1 守恒分配/区域/ENC。
实机 mask、横向边界、真实 12 点、全部大面候选裁剪策略、物理离散/step 收敛、
事件生产及峰宽外推均未完成。本提交后立即停止待独立 Kimi 审阅。
