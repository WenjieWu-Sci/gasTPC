# S4-2b：run_steps → 布局 → 扩散 → 区域 → ENC 完整离线响应

状态：**实现及端到端验证完成，待独立 Kimi 审阅；不是生产或峰宽研究验收。**

## 实现边界

新增 [`offline_response.py`](../offline_response.py) 和
[`tools/run_response.py`](../tools/run_response.py)，连接当前 CSV、S4-2a 凸布局/mask、
S4-1 守恒分配/区域/ENC 与 synthetic transport 校验。
[`response_synthetic_ar.json`](../config/response_synthetic_ar.json) 是显式 Ar 测试配置，
不是未闭合 12 点数值。S4-1 `select_region` 仅泛化 cell 身份/readable 校验以复用凸 cell，
数值规则不变；S4-1 109 项回归保持通过。

同时读取 run_steps 和 run_events，严格检查 schema、重复/歧义记录、n_hits、
Edep/NIEL/Eion 和 primary/surviving 总量。每 hit `n_e` 为 surviving、`n_e_primary` 为分母；
没有第二次 W 电离或 Fano 抽样。W 仅用于最终 `Ehat=W*Qhat/1000`，F 只记录。
零沉积、零 primary 和不可达事件均保留但不进入峰统计。

机器接口、完整 CLI 和 manifest 字段见 [`references/response.md`](../references/response.md)。
manifest 明确为 `OFFLINE_RESPONSE_ONLY_NOT_GEANT4_RUN_MANIFEST`，记录输入/布局/mask/
transport hash、W/F/ENC、区域规则、seed 派生、代码 dirty provenance、计数和输出 hash。

## 验证结果

[`tests/test_offline_response.py`](../../../tests/test_offline_response.py) 共 **47 项检查、
9 个输入反例**，使用 Python 3.12.3、NumPy 2.5.3、SciPy 1.18.1，无新依赖或新 G4 事件。

### 合成 CSV 与拒绝路径

- 5 事件：2 个 OK、1 个 ZERO_DEPOSITION、1 个 ZERO_PRIMARY、1 个 REGION_UNATTAINABLE；
  总 primary/surviving/attachment=1350/1320/30。所有实际互斥账本误差为 0。
- 非等权 600/400 在 50% 完整 primary 目标下只选 600，未按面内电荷重归一化；
  不可达事件的未选可读/不可读/面外/attachment=80/40/100/30，与 primary=250 严格闭合。
- σ=0 共享边只归一个 cell，cell/channel/position/role 保留；ENC0/70 和 Ehat 配对正确。
- 同输入同 seed 的 events/cells/manifest 均逐字节一致；改变事件文件顺序不改变响应 CSV。
  改 diffusion seed 不改变 ENC/掩码，改 ENC seed 不改变分配/掩码。
- 缺 drift_cm、坏 steps hash、布局/mask 不匹配、重复 step、重复 eventID、
  事件能量不闭合、zero-attachment 不等、非 synthetic 配置、负 drift 共 9 类均拒绝。
  空 events/steps 文件得到显式零计数，不虚构事件。

### 既有 S3-1 诊断事件端到端

输入 `/home/wuwenjie/Data/gasTPC-energy-resolution/s3-1-cathode-hemisphere-5ywPeA/`
的 1 个既有事件、15 step 和理想 98 布局/mask：

- primary=surviving=**3453**，attachment=0，Edep/NIEL/Eion=100/9.06596/90.934 keV。
- 99.99% 完整 primary 区域选择 **M=2**，期望保留比例 **0.9999927142**。
- 实际所选/面外/守恒残差=3453/0/0；`Qhat0=3453`，
  **Ehat0=91.1592 keV**；两条稀疏 cell 的 ENC0 总和为 3453。
- `candidate_cell_evaluations=98*15=1470`，同输入重放的 events/cells/manifest 逐字节一致。
- manifest SHA256 `d9c5ade11e1cfd4f5ddbc749f357b19abe7ab87448ab2be8eb29f522fd137acd`；
  源场强与 synthetic 响应场强差异明确记录，完整 G4 manifest 仍 OPEN。

### 全大面少量 step 性能与守恒

仅 1 个合成事件、2 step，位置分别在原点和 300 mm 附近，primary/surviving=1000/1000：

- 对全部 9271 cell × 2 step = **18542 次 cell 评估**，实际 QUADPACK 调用评估 6972 次；
  没有候选裁减或静默丢尾。
- M=2、Qhat0=1000、Ehat0=26.4 keV，cell+outside 和实际账本严格闭合，稀疏输出 2 行。
- 本机墙钟约 **0.502 s**；这是少量合成 step 性能快照，不是完整物理样本吞吐承诺。
  大面生产前仍需有误差界的候选裁减/缓存和独立资源预算。

## 证据与回归

最终证据根：`/home/wuwenjie/Data/gasTPC-energy-resolution/s4-2b-offline-response-aeRPgP/`。
测试输出位于 `validation-final3/`，包含合成响应、S3-1 响应及重放、大面响应、
负例、`validation.json` 和 `validation-summary.csv`。原始大输出仅 Data；
Git 保存 [`结果 JSON`](s4-2b-offline-response-validation.json)、
[`摘要 CSV`](s4-2b-offline-response-summary.csv) 和本报告。

S4-1 109 项、S4-2a 56 项及既有 319932、16、35、50、111、420086、400155、75 项、
S3-2 当前 CSV 读回和 G4 parallel=2 构建均通过，无新事件。
S4-2a `f900920052524107b842e747c18b4adf33f43008` 已获独立 Kimi PASS：
`/home/wuwenjie/Data/gasTPC-energy-resolution/review-s4-2a-f900920-20261119/evidence/review-summary.json`。

实机 readable mask、98 横向气体边界、真实 12 点输运、完整 Geant4 manifest、
生产级候选裁减、物理离散/step 收敛、正式生产和峰宽外推仍 OPEN。
本提交后立即停止，待独立 Kimi 审阅，不自动进入后续阶段。
