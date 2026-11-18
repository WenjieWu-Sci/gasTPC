# S1-toolchain-1：Magboltz 11.21 工具验证与代表点

状态：工具链和代表点结果待独立 Kimi 审阅；本交付不生成全部 12 点，不把代表点写回分辨率模型。
S2c-1 的固定提交和独立审阅状态不因本任务改变。

## 工具身份与已执行安装

本任务开始前，协调已在 `imp-ubuntu` 完成用户授权的 `apt-get update` 和四包安装：
`gfortran-13`、`gfortran-13-x86-64-linux-gnu`、`libgfortran-13-dev`、`libgfortran5`，
0 升级、0 删除、42.1 MB；本任务没有重复安装、下载或覆盖。

- 编译器：GNU Fortran `13.3.0-6ubuntu2~24.04.1`；hello 证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/toolchain-check-766RLc/`。
- 官方页面：`https://magboltz.web.cern.ch/magboltz/`，标版本 11.21，页面更新 24 Jul 2026；
  源 URL：`https://magboltz.web.cern.ch/magboltz-11.21.f`。
- 源文件：`/home/wuwenjie/software/magboltz/11.21/source/magboltz-11.21.f`，
  102980 行、4480806 bytes，SHA256
  `efa3244aa7c033872864997ee005b50d3732a59080e3957d13be9bf6d9569cbc`。
- 已授权构建命令：`gfortran-13 -O2 -std=legacy`；`build/build.log` 无诊断。
  二进制 `/home/wuwenjie/software/magboltz/11.21/bin/magboltz-11.21`，2953256 bytes，
  SHA256 `4ab883f7cdd44acb032495f56ed274f33c4031ef68a816cb20931efad2f5117a`。
- 源文件头部实际仍打印 `PROGRAM MAGBOLTZ 2 VERSION 11.20 NOVEMBER 2024`，
  与官方文件/索引的 11.21 标识不一致；本报告保留两者，不改源码、不隐瞒版本差异。
- 包版本和 hash 的原始证据：最终证据目录的 `packages.txt`、`tool-hashes.txt`、
  `toolchain_identity.json`、`source-contract.txt`、`source-input-cards.txt`、
  `source-output-contract.txt`、`reference-hashes.txt`。

## 实际输入合同

11.21 源码 `READIN` 使用自由格式五字段首卡，而旧 usage 网页仍显示较短首卡；
以实际源码为准。每次运行四个数据卡加完整终止卡：

```text
NGAS NMAX IPEN ITHRM EFINAL
NGAS1 NGAS2 NGAS3 NGAS4 NGAS5 NGAS6
FRAC1 FRAC2 FRAC3 FRAC4 FRAC5 FRAC6 TEMP_C TORR
EFIELD_V_per_cm BMAG_kG BTHETA_deg
0 0 0 0 0.0
```

纯气摩尔分数 1.0 对应 `FRAC=100.0`，气号 Ar=2（2014）、Xe=7（2013）。
`ITHRM=1` 启用输入温度，`IPEN=0`，`B=0`、`BTHETA=0`，`EFINAL=0` 表示自动能量上限。
NMAX=10 经源码 `NSCALE=40000000` 对应 **400000000 real collisions**；不以较低 NMAX
冒充正式代表点。温度严格由 `293.15 K−273.15=20°C`，压力使用批准常数：

```text
P_Torr = P_bar * (100000/101325) * 760
N_cm^-3 = P_bar*100000/(Z*k_B*T)/1e6
E/P = E_V_per_cm/P_bar
E/N [Td] = E_V_per_cm/N_cm^-3/1e-17
```

| 点 | 输入压力 Torr | T °C | E V/cm | E/P V/(cm bar) | N cm⁻³（Z=1） | E/N Td |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Ar 1 bar | 750.061682704170 | 20 | 200 | 200 | 2.47073870579564e19 | 0.809474508700 |
| Xe 10 bar | 7500.616827041697 | 20 | 75 | 7.5 | 2.47073870579564e20 | 0.0303552940763 |

最小启动验证先用单独 `0` 终止卡，因实际五字段 list-directed READ 在 EOF 处失败；
失败日志保留在 `/home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-11.21-tUZIKq/`。
改为完整 `0 0 0 0 0.0` 后启动退出 0。未修改官方源码。

## 运行与独立抽提

可复现脚本为 `tools/magboltz_representative.py`，使用文件 stdin/stdout，不启动交互等待；
`tools/extract_magboltz.py` 独立解析原始输出。每个点保存 `input.txt`、
`input_metadata.json`、`manifest.json`、原始 `stdout.log`/`stderr.log` 和抽提 JSON。
`RUN_COMPLETE` 只表示进程返回 0 且所有输出标记齐全；`INCOMPLETE` 不得消费。
末能量 bin<500 是源码建议的系统误差检查，单独记录，不等于物理模型已验证。

源码输出 common block 的速度单位是 cm/s、扩散是 cm²/s、误差是 %；文本速度为
`microns/nanosecond`，扩散宽度为 `microns/centimeter**0.5`。抽提器使用：

```text
vd_cm_per_us = (printed microns/ns) * 0.1
CT_mm_per_sqrt_cm = 10*sqrt(2*DIFTR_cm2_s/(vd_cm_per_us*1e6))
CL_mm_per_sqrt_cm = 10*sqrt(2*DIFLN_cm2_s/(vd_cm_per_us*1e6))
CT/CL error_% = 0.5*sqrt(D_error_%^2 + vd_error_%^2)
```

同时与打印的 μm/√cm（除以 1000）和打印误差比较；B=0 时 DIFTR/DIFLN 是漂移坐标系的
横/纵向扩散，不把 DIFTR 静默解释为径向 RMS。打印误差已四舍五入，独立计算保留未舍入值。

## 代表点结果

### Ar 1 bar、200 V/cm

- 运行目录：`/home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-11.21-XufDHK/Ar-1bar-200Vcm/`。
- 自动 EFINAL=8.00 eV；400000000 real collisions；返回码 0，输出完整，末能量 bin=0。
- 墙钟 **323.296 s**，user CPU **322.985 s**，system CPU **0.022 s**。
- 原始输出 SHA256：`06c7ee5a1e47c29ec56598fae190db98838935c4437f7f8cb5aeb5c8fe8ef84e`。
- `vd=0.2797 cm/us`（打印误差 0.60%）；`DIFTR=4643 cm²/s`（6.41%）；
  `DIFLN=744.2 cm²/s`（5.30%）。
- 独立换算 `CT=1.822082791 mm/√cm`，误差 3.2190%；`CL=0.729480349 mm/√cm`，
  误差 2.6669%。打印宽度换算值为 1.822022、0.729468 mm/√cm，相对差
  3.34e-5、1.69e-5；末 bin 和 real collision count 均通过完整性检查。

### Xe 10 bar、75 V/cm

自动范围原始尝试目录：
`/home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-11.21-XufDHK/Xe-10bar-75Vcm/`。
该次运行返回码虽为 0，但只有 `INTEGRATION ... 0.71 EV` 和
`WARNING ENERGY OUT OF RANGE`，缺少 vd/D/CT/CL 及末 bin 标记，状态 **INCOMPLETE**，
耗时 24.592 s；不抽提、不使用其部分输出。

最小输入修正为显式 `EFINAL=8.0 eV`，新目录：
`/home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-11.21-Xe-efinal8-k5QQ3f/`。其余压力、温度、场、NMAX、热运动和 B 条件完全相同。

- 修正运行返回码 0、输出完整，400000000 real collisions，末能量 bin=0；
  墙钟 **458.004 s**，user CPU **457.697 s**，system CPU **0.023 s**。
- 原始输出 SHA256：`39e81e88c9b0877b4533eba2dfa82263a4b629add191daf372e7e8b19ccea0ba`。
- `vd=0.01906 cm/us`（打印误差 17.20%）；`DIFTR=95.54 cm²/s`（33.54%）；
  `DIFLN=141.4 cm²/s`（48.5%）。
- 独立换算 `CT=1.001258390 mm/√cm`，误差 18.8466%；`CL=1.218086849 mm/√cm`，
  误差 25.7298%。打印宽度换算值为 1.001216、1.217821 mm/√cm，相对差
  4.23e-5、2.18e-4；real collision count 和末 bin 检查通过，但统计误差很大，
  该点只能作工具/格式代表试算，不能宣称达到正式输运表精度。
- 两种 EOS 数密度口径的相对差为 1.44486e-7（源码 ALOSCH/CORR 对批准理想 N），
  已写入抽提 JSON；这不是统计误差或真实气体 EOS 验证。

## 复现与剩余预算

准备/运行/抽提命令模板（输出目录必须为新目录，避免覆盖旧证据）：

```bash
python3 studies/energy_resolution/tools/magboltz_representative.py \
  --output-dir "$RUN_DIR" --point Ar-1bar-200Vcm --run --timeout 3600
python3 studies/energy_resolution/tools/magboltz_representative.py \
  --output-dir "$RUN_DIR" --point Xe-10bar-75Vcm --efinal-eV 8.0 --run --timeout 3600
python3 studies/energy_resolution/tools/extract_magboltz.py \
  --point-dir "$RUN_DIR/Xe-10bar-75Vcm" --conditions "$RUN_DIR/conditions.json"
```

同一二进制/输入的复跑目录为
`/home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-11.21-Xe-efinal8-repeat-AgzkUs/`。
复跑墙钟 **457.976 s**，`stdout.log` 与首次修正 Xe 运行逐字节一致，SHA256 均为
`39e81e88c9b0877b4533eba2dfa82263a4b629add191daf372e7e8b19ccea0ba`；抽提值也一致。
复现声明仅限该 Linux 主机、相同源码/
二进制、输入及运行环境；源码含固定 RM48 初始化记录，不提供本任务新增的跨平台 seed 保证。

两个成功代表点、一次自动范围失败和一次复跑的累计作业墙钟为 **1263.868 s（约 21.1 min）**，
详细分解见各自 manifest。按 Ar 的 NMAX=10 实测约 5.4 min/点，
12 点粗估约 65 min CPU（未含 Xe/场强差异、失败重试和复跑），在原约 2 h 墙钟/8 CPU·h
预算内可能可行，但不能据此直接启动全部 12 点。Ar 的 D 误差约 5–6%，换算 CT/CL 约 2.7–3.2%，
距离先前约 1% CT 精度提案仍远；若靠增加碰撞数达到约 1%，粗略需约一个数量级的样本/时间，
应先在独立审阅后决定提高 NMAX、重复样本或接受何种统计精度，并申请相应预算。
建议下一步仅按审阅后的 12 点清单和精度门槛分批执行，不把本轮代表点外推成完整气体表。

## 边界与下一 gate

本轮没有消费输运值到分辨率模型，没有修改 PLAN、CONTRACTS、S2c-1 或生产 C++，
没有安装额外依赖、修改官方源码、运行 Geant4 事件或启动全部 12 点。
S1 其余输运点和实机几何输入仍 OPEN；S2c-1 仍按原独立审阅流程等待。
本提交本身等待独立 Kimi 审阅及协调下一步放行。
