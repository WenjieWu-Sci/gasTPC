# Ar 10 bar、200 V/cm 输运点（NMAX=100）

状态：**RUN_COMPLETE / EXTRACTED_FOR_REVIEW，待独立审阅；未启动其它点或全 12 点。**

- 纯 Ar、绝对 10 bar、200 V/cm、293.15 K、B=0、NMAX=100（4×10^9 real collisions），单 CPU。
- 自动 EFINAL 成功，无显式替代值、失败重试或 seed 修改。末 bin=0，stderr 为空。
- wall=3663.680826 s，user CPU=3660.657780 s，符合原 2 h 墙钟预算。
- vd=0.1553 cm/us（误差 0.18%）；CT=1.189674399605466、CL=0.44112482810759535 mm/sqrt(cm)，
  误差分别 0.4491102314577124%/0.4589117562233506%。
- stdout SHA256 `2c2a58c10e420c8d378a92e45e1e6ff11fcef6aef36c0611c374de88de3b9442`；manifest/stdout/输入/抽提 hash 均保存在
  [`ar10bar-200Vcm-transport.json`](ar10bar-200Vcm-transport.json)。

证据：`/home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-ar10bar-200Vcm-PAXCyd/`。后续 S5b 响应只使用上述 10 bar 匹配参数，不复用 1 bar 输运值。
