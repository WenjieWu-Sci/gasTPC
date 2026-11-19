# S5 core pilot 运行与响应约定

本入口只对应六类各 50 事件的 ideal pilot，不是实机最终预测或完整生产框架。

## 命令

```bash
# 在 imp-ubuntu:/home/wuwenjie/gasTPC，先 source 既有 Geant4 环境。
python studies/energy_resolution/tools/run_core_pilot.py \
  --output-root /home/wuwenjie/Data/gasTPC-energy-resolution/s5-core-pilot-NEW \
  --events 50 --jobs 2 --timeout 3600

python studies/energy_resolution/pilot_response.py \
  --deposit-root /home/wuwenjie/Data/gasTPC-energy-resolution/s5-core-pilot-NEW \
  --array98-layout LAYOUT98.json --array98-mask MASK98.json \
  --large-layout LARGE.json --large-mask LARGE_MASK.json \
  --output-dir /home/wuwenjie/Data/gasTPC-energy-resolution/s5-core-pilot-NEW/analysis

python studies/energy_resolution/tools/plot_core_pilot.py --analysis-dir ANALYSIS_DIR
python tests/test_core_pilot.py --analysis-dir ANALYSIS_DIR
```

实际解释器为 `/home/wuwenjie/nvdex-tpc-readout-analysis/.venv/bin/python`。
不得覆盖旧目录。runner 使用 `/run/beamOn 50` 和现有 `build/gasTPC`，宏观场强为 0；
只有后处理输运使用 Ar 1 bar/200 V/cm 的已审 NMAX100 点。

## 输入、种子与身份

A–F 的配置、macro、stdout/stderr、点 manifest 和输入 CSV hash 均在各自点目录。
random_seed=51011/51021/51031/51041/51051/51061；ionization_seed 对应
61011/61021/61031/61041/61051/61061。扩散/ENC 根种子按排序后点索引分别为
`71000+100*i` 和 `81000+100*i`，事件子流沿用已审 SHA256→PCG64 派生。
每点 response manifest 保存布局/mask/输运/W/F/ENC/区域规则、种子、代码 revision、
dirty provenance 和输出 hash。同一份 Geant4 沉积同时产生 ENC0/70，不重复轨迹。

## 最小响应与统计口径

- 每个 surviving 电子只抽一次读出面二维高斯位移，`sigma=1.887206*sqrt(drift_cm)` mm；
  不模拟逐电子漂移轨迹，不再次 W 换算或 Fano 抽样，Ar attachment=0。
- KD-tree 查询最多两个最近中心，再以实际凸 cell 顶点检查归属；无包含 cell 记 outside。
  ideal mask 全可读；实机 mask 和横向边界仍是限制。
- 以无噪声实际电子计数作 **MC qbar 代理**，按完整 primary 的 99.99% 选择最小可读前缀。
  这不是 S4-1 的解析 qbar 积分；失败保留 REGION_UNATTAINABLE，不归一化补回损失。
- 每选中 cell 每事件一次 Normal(0,70²)，ENC0/70 共用电子分配和掩码，负噪声不裁剪。
- 输出每事件 Edep/NIEL/Eion、primary/surviving/outside/unselected/M/Qhat/Ehat 和守恒残差；
  全部 OK 事件进入对应谱，不按沉积能量或峰位二次筛选。区域失败不进入峰统计。
- 同时报告 `2.355*sample_sigma/mean` 与同一样本 KDE 峰位的数值 FWHM/E_peak。
  N<3 不定义数值 FWHM；N<20 标为不足稳定宽度。逃逸、全能率、区域成功率和 M 分母单列。

首批只用于发现物理主导项和决定下一轮，不给实机性能承诺。
