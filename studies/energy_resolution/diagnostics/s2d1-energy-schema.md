# S2d-1：NIEL/Eion 能量口径与 primary/surviving 输出

状态：实现和聚焦读回验证完成，待独立 Kimi 审阅；不是完整 manifest、坐标改造或生产验收。
S2c-2 已 PASS，Magboltz 任务和 12 点安排未被本步改变。

## API 与计算合同

本机 Geant4 11.4 `G4Step.hh` 对 `GetTotalEnergyDeposit()` 的注释是 Total energy deposit，
对 `GetNonIonizingEnergyDeposit()` 的注释是 Total non-ionizing energy deposit。
`SteppingAction` 对每个活性气体 step 记录：

```text
Edep_total = GetTotalEnergyDeposit()
NIEL       = GetNonIonizingEnergyDeposit()   // 子项，不额外相加
Eion       = Edep_total - NIEL
```

严格要求有限且 `0 <= NIEL <= Edep_total`、`Eion >= 0`；不设置隐藏数值容差，
不把负值或子项超总量静默改为 0。`Edep_total>0` 且 `Eion=0` 的纯 NIEL step 仍保留，
其 multinomial 权重为零。`EventAction` 只把逐 hit `ionizationEnergyDeposit` 转换为 eV，
继续一次事件级总 Fano 和条件 multinomial；全零 Eion 事件不耗电离随机流，域外保护不变。

## 输出 schema（能量均为 keV，电子数为 e−）

旧字段含义不变，新增字段追加；旧研究读取 `edep/n_e` 时仍分别得到总沉积和 surviving。

| 输出 | 保留旧字段 | 追加字段 |
| --- | --- | --- |
| `*_steps.csv` | `eventID,trackID,pdg,x_mm,y_mm,z_mm,edep_keV,n_e,creator`；`n_e`=surviving | `niel_keV,eion_keV,n_e_primary` |
| `*_events.csv` | 原 11 列，含 `edep_total_keV` 和无沉积 `-999` sentinel | `niel_total_keV,eion_total_keV,n_e_primary_total,n_e_surviving_total` |
| `*_summary.csv` | `Events,TotalHits,TotalElectrons`（surviving）及旧平均值 | `TotalPrimaryElectrons,TotalEdep_keV,TotalNIEL_keV,TotalEion_keV` |
| ROOT `tpc` | `edep`、`nElectrons` 等旧分支 | 每 hit `niel,eion,nPrimaryElectrons`；每 event `edepTotal_keV,nielTotal_keV,eionTotal_keV,nPrimaryElectronsTotal,nSurvivingElectronsTotal` |

`TPCHit` 同步保存 `energyDeposit`、`nonIonizingEnergyDeposit`、`ionizationEnergyDeposit`、
`nPrimaryElectrons` 和旧 `nElectrons`；attachment 仍只在事件分配后按段执行一次。
无沉积事件仍写事件行，能量/电子总量为零，几何 sentinel 不变。

## 验证

- Geant4 11.4 / GCC 13.3 parallel=2 构建链接成功。
- 既有 50+111 回归及 S2c-2 事件电离 420086 项检查通过。
- `tests/check_energy_schema.py` 用标准库读回 CSV，检查旧列前缀、新增列、逐 step
  `Edep=NIEL+Eion`、事件汇总、summary、primary≥surviving 和 Ar/Xe 相等。
- 默认 stream 能量打印有舍入；读回使用明确 `rel=1e-6、abs=1e-3 keV` 容差，
  最大残差为 `6.3e-5 keV`。该容差仅用于文本读回，生产 NIEL 检查没有容差。
- 当前环境 `ROOT_DIR-NOTFOUND`，ROOT 分支完成代码审查但未做 ROOT 运行读回；
  文本 CSV 路径已实际读回。

复现读回：

```bash
python3 tests/check_energy_schema.py --run-dir "$RUN_DIR" --prefix alpha100 \
  --requested-events 2 --noble
python3 tests/check_energy_schema.py --run-dir "$RUN_DIR" --prefix gamma \
  --requested-events 2 --noble
```

## 诊断事件证据（请求不超过 10）

原始证据目录：`/home/wuwenjie/Data/gasTPC-energy-resolution/s2d1-energy-schema-Eha0C8/`。

1. 首次长程 5.486 MeV α 的 4 事件探针因未加载 Geant4 库先在 0 事件前退出；
   加载既有 `geant4.sh` 后运行约 4 分钟仍无完成事件且内存增长，随后仅终止本任务进程。
   `probe*.stdout/stderr/exit/time` 和空输出保留，未作为完成样本或用于数值结论。
2. **2 个 100 keV α 诊断事件完成**：21 个 step，`pure_niel_steps=1`，
   `zero_eion_events=0`。总量为 Edep=201.146 keV、NIEL=13.4636 keV、Eion=187.683 keV，
   primary=surviving=7110。一个纯 NIEL step 的 `niel_keV=0.604082`、`eion_keV=0`、
   `n_e_primary=0`、`n_e=0`，证明纯 NIEL 不被误送入 W 换算。
3. **2 个 662 keV γ 诊断事件完成但无沉积**：0 step、0 电子，两个 zero-Eion 事件，
   旧 `-999` 坐标 sentinel 和 summary 均通过读回。

因此本步请求计数为长程 α 4 + 短程 α 2 + γ 2 = **8**，完成可读回事件为 **4**；
长程失败不通过事件挑选掩盖。配置、宏、日志、原始 CSV、退出状态、schema-validation JSON
均在上述 Data 目录。未运行第 9 个或更多事件。

## 后续限制与 gate

本步没有引入完整 run manifest，也没有完成阳极活性面漂移距离、P/T/rho、几何/发生器、
输运或 ENC 后处理。ROOT 实机读回、完整有效配置身份、所有 primary 的运动学输出和
真实研究样本仍需后续独立授权与审阅。低正均值事件模型的域外拒绝仍保留，旧低能样本
不在本步兼容承诺或重跑范围内。
