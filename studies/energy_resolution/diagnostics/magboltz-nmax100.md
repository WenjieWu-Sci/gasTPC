# NMAX=100 Ar/Xe 输运诊断点

状态：两个授权诊断点均完成并抽提，结果待独立 Kimi 审阅；未启动其它点或全 12 点。
S2e-1 `81904230e6f65721872b9264c2ff77d3b97614ce` 已 PASS；
Magboltz manifest 抽提边界修复 `0d886c7` 已 PASS。

## 条件与工具身份

- Ar：纯气 100%，绝对 1 bar、200 V/cm，自动 EFINAL（实际 8.0 eV）。
- Xe：纯气 100%，绝对 10 bar、75 V/cm，显式 EFINAL=8.0 eV。
- 两点均 293.15 K/20°C、B=0、Z=1 理想 EOS；压力按 `P_bar*(100000/101325)*760`
  转为 Torr，气号 Ar=2/Xe=7，ITHRM=1，NMAX=100，即每点 **4,000,000,000 real collisions**。
- 使用已审官方源 hash `efa3244a…9cbc` 和二进制 hash `4ab883f7…f5117a`，
  未改官方源码、未安装新依赖、未运行 Geant4 事件、未改变随机 seed。
- 新运行器参数 `--nmax` 默认仍为 10；本任务显式 `--nmax 100`，NMAX=9 的拒绝测试通过。
  输入、条件、源码/二进制/输出 hash、原始 stdout/stderr、manifest 和 time 均保存在 Data。
- 输出根：`/home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-nmax100-Zk8b1n/`。

复现命令（每个输出根独立，避免覆盖条件文件）：

```bash
python3 studies/energy_resolution/tools/magboltz_representative.py \
  --output-dir "$RUN_ROOT/Ar" --point Ar-1bar-200Vcm --nmax 100 --run --timeout 6000
python3 studies/energy_resolution/tools/magboltz_representative.py \
  --output-dir "$RUN_ROOT/Xe" --point Xe-10bar-75Vcm --nmax 100 --efinal-eV 8.0 --run --timeout 6000
python3 studies/energy_resolution/tools/summarize_magboltz_nmax100.py \
  --run-root "$RUN_ROOT" \
  --ar-baseline /home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-11.21-XufDHK/Ar-1bar-200Vcm/transport_extract.json \
  --xe-baseline /home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-11.21-Xe-efinal8-k5QQ3f/Xe-10bar-75Vcm/transport_extract.json
```

## 完整性与耗时

两作业并行，均为 `RUN_COMPLETE`、`returncode=0`、stderr 为空、末能量 bin=0，
实际 stdout SHA256 与 manifest 一致后才抽提。自动能量范围失败没有被消费。

| 点 | wall (s) | user CPU (s) | system CPU (s) | 状态 |
| --- | ---: | ---: | ---: | --- |
| Ar | 3218.759 | 3216.882 | 0.031 | RUN_COMPLETE |
| Xe | 4503.352 | 4502.158 | 0.030 | RUN_COMPLETE |

并行墙钟 **4503.353 s（约 75.1 min）**，两作业 wall 合计 7722.112 s（约 2.145 CPU·h），
符合原 2 h 墙钟/最多 2 个单 CPU 作业限制，未触及单点 6000 s 超时。

## 抽提结果与精度提案

误差百分比来自 Magboltz 输出的 vd/D 误差，CT/CL 由同一独立公式换算并含 vd 误差传播。
提案为 `δvd/vd<=0.2%` 且 `δCT/CT<=1%`、`δCL/CL<=1%`，不放宽判定。

| 点 | vd (cm/us) | vd 误差 | CT (mm/√cm) | CT 误差 | CL (mm/√cm) | CL 误差 | 提案 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Ar | 0.2819 | 0.14% | 1.887206 | 1.3368% | 0.733480 | 1.3518% | **未满足**（仅 vd 达标） |
| Xe | 0.01708 | 4.81% | 0.915902 | 10.8304% | 0.908456 | 11.4553% | **未满足** |

Ar 的 DIFTR/DIFLN 为 5020.0/758.3 cm²/s（误差 2.67%/2.70%）；
Xe 为 71.64/70.48 cm²/s（误差 21.12%/22.40%）。
因此即使 NMAX=100，Xe 低场输运仍不能作为高精度气体表使用。

## 与 NMAX=10 的比值及缩放限制

`1/sqrt(10)=0.316228` 只是统计误差缩放参考；同 seed 增加 NMAX 不构成独立统计样本，
积分网格、能量接受和随机游走尾部分布也会改变，不能要求所有误差严格按该比例下降。

| 点 | vd 值比 | CT 值比 | CL 值比 | vd 误差比 | CT 误差比 | CL 误差比 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ar 100/10 | 1.00787 | 1.03574 | 1.00548 | 0.23333 | 0.41529 | 0.50688 |
| Xe 100/10 | 0.89612 | 0.91475 | 0.74581 | 0.27965 | 0.57466 | 0.44522 |

NMAX=10 的 Xe 大误差不能简单外推为实测精度；本次 NMAX=100 实测误差仍很大，
且相对 NMAX=10 的 vd/CT/CL 数值变化需要在解释任何分辨率结论前单独评估。
D 的比值和全部原始/基线字段见 `magboltz-nmax100-results.json`。

## 后续预算建议与边界

- **不启动全 12 点。** 按代表点线性估算，NMAX=100 全矩阵约需 13 CPU·h，
  超过此前 8 CPU·h 预算，而且两点尚未达到精度提案，不能先扩大点阵再讨论精度。
- 如继续，应先由协调/独立审阅决定精度验收口径：是否只继续代表点提高 NMAX、
  如何处理 Xe 低场大统计误差、以及是否需要真正独立的 seed/构建。
  独立 seed 需要另行审查源码/构建身份；当前同输入复跑不能替代独立统计样本。
- 自包含输入、条件、hash 和结果在 Git 的 `magboltz-nmax100-results.json` 与
  `magboltz-nmax100-summary.csv`；大原始输出只留 Data。
- 本交付不把输运值写回分辨率模型，不声称真实 EOS 已验证，不完成全矩阵或生产验收。
