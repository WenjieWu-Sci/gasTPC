# 纯 Xe 10 bar、75 V/cm 双电子全能峰与 ENC

2026-11-21，imp-ubuntu，代码 99bc204。纯 Xe、293.15 K、W=22 eV、F=0.15，大场笼直径 1.2 m、漂移 1.6 m、12 mm 理想六边形读出。阴极内侧 1 mm 双电子源，两条初始方向均朝内；Geant4 宏观场力关闭，75 V/cm 用于离线输运。沿用 NMAX=100 的 Xe 输运点，CT=0.915902、CL=0.908456 mm/√cm，vd=0.01708 cm/μs。CT 统计误差约 11%，下列结果使用中心值。

| Q 样本 | 气体全能/生成（Wilson 95%） | 区域 OK/生成 | 全能且区域 OK/生成 | 全能且区域 OK 的 M 均值/中位数/范围 |
|---|---:|---:|---:|---:|
| ¹³⁶Xe，2457.8 keV | 11/50，22%（12.8–35.2%） | 49/50 | 11/50 | 137.4 / 138 / 99–201 |
| ⁸²Se，2997.9 keV | 4/50，8%（3.2–18.8%） | 49/50 | 3/50 | 157.0 / 156 / 131–184 |

两行都在 Xe 中。气体全能用真值 |Edep−Q|≤max(1 keV,0.001Q)，区域按实际无噪声 MC 电子计数选取，要求覆盖 primary 的 99.99%。⁸²Se 第 4 个全能事件有 2226/136622 个电子落在面外，无法定义成功求和的 M。每档 ENC 共用实际沉积、扩散、掩码和标准正态噪声抽样；逐通道缩放，保留负值。每个核素只生成 50 个独立物理事件。

| ENC (e⁻ RMS) | ¹³⁶Xe 实际配对 Rσ | ¹³⁶Xe 模型 FWHM/峰位 | ⁸²Se 实际配对 Rσ | ⁸²Se 模型 FWHM/峰位 |
|---:|---:|---:|---:|---:|
| 0 | 0.206% | 0.273% | 0.128% | 0.247% |
| 15 | 0.482% | 0.457% | 0.249% | 0.406% |
| 20 | 0.615% | 0.559% | 0.325% | 0.495% |
| 70 | 2.025% | 1.725% | 1.150% | 1.520% |

实际配对宽度 Rσ = 2.355 × 样本标准差/均值。实际 ¹³⁶Xe 谱的 Scott KDE 在 ENC=0、70 时单峰，探索性 FWHM/峰位为 0.257%、2.793%；15、20 时双峰。⁸²Se 只有 3 个入峰事件，无法稳定估计实际 FWHM。

模型列为理想的条件预测。每个全能且区域 OK 事件取实际电离能 Eion、保留比例 a=qhat0/primary 和 M。高斯核中心为 a Eion，方差为 a² F W Eion + M(W ENC)²，能量单位 keV。均权混合各事件概率密度后，对单峰数值求半高全宽/峰位。这一步解析平均 Fano 与 ENC，不对已波动的事件电荷再次抽 Fano；固定样本拓扑和收集比例，忽略其进一步涨落、真实读出和输运系统误差。模型交叉 1% 所需 ENC 约为 39.5、45.2 e⁻ RMS。单次小样本的 Rσ 和条件模型 FWHM 采用不同宽度定义。两者均未验证实验室 alpha 门槛或实机分辨率。

## 核对与复现

- Ar `bc317a8`（单点输运）与 `0194284`（六组各 50 个 Ar 事件的 pilot 证据）经 Codex 快速核对通过。前者核对四项原始文件哈希及 CT/CL 单位换算，后者核对输入、匹配输运、全能计数、ENC 配对及在被审版本重跑的 46 项检查。
- 执行根目录为 `/home/wuwenjie/Data/gasTPC-energy-resolution/xe10bar-qpair-Nhv1LY/`。保留 review-verdict.txt、check/validation.json、deposits/、response/、逐事件 paired-enc.csv、xe-enc-results.json 与 xe-enc-validation.json。另由逐通道电荷和噪声独立复算全部成功事件四档能量，核对 100 个事件各有两个初级电子及动能和。验证文件另列探索性事件级配对 bootstrap。
- 复现时使用新目录。加载既有 Geant4 环境，在 gasTPC 根目录用已配置的 Python 运行 `studies/energy_resolution/tools/run_core_pilot.py --gas Xe --pressure-bar 10 --events 50 --jobs 2 --output-root <新目录>/deposits`。将执行根目录下 run-response.py、scan.py、validate.py 放入新目录，从同一 checkout 设 PYTHONPATH 为 checkout，依次执行三个脚本。新目录与原执行根目录位于同一 Data 父目录。既有 deposits/response manifest 保存源文件、种子和哈希。
