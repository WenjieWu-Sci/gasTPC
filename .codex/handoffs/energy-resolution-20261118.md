# gasTPC 能量分辨率研究 — 执行 handoff

更新：2026-11-20 · 状态：IN-PROGRESS（S4-2c 停止；S5 边界接口与 S5b Ar 10 bar 首批结果待独立审阅）。

## 安全暂停与恢复记录

- 用户于 2026-11-18 12:20 +08:00 明确要求“暂时断开连接，暂停开发”。
  立即停止 S2e-1 和一切新任务；不启动模拟/测试长作业、安装、输运点或有场长程事件。
- 父 revision：`9cb5d05b612768407bf0b7ba3b8136e4bbec0975`。
  当前协调、实施、独立审阅均为 Kimi 3.1 Pro；审阅会话
  `ses_e15488ca7ffeEgQOHuj7A0JVGM` 已 idle。
- **WIP SHA：`e70aa039e1dfe47d2e3ecb98e08f4132274dad96`（历史暂停点，未验收）**。
  提交信息为 `wip: pause ideal EOS and anode drift work`；这是未验收暂停点，
  不宣称 S2e-1 完成或通过，也不 amend/push。
- 已保留 WIP：理想 EOS/漂移几何辅助文件、DetectorConstruction 的 EOS/内侧面接入、
  SteppingAction 的阳极距离计算、RunAction/CSV/ROOT 的 drift 字段、schema 读回改动及
  `tests/test_drift_eos.cc`。未 reset、stash 或删除任何现有工作。
- 已有证据仅包括代码写入及不完整聚焦尝试：`test_drift_eos` 曾编译，但运行在
  GDML fixture 格式相关拒绝断言处停止（`FAIL: Expected rejection containing requires explicit`）。
  EOS 参考值比较容差曾调整为 5e-12，但完整测试未通过；S2e-1 的 G4 构建、
  完整几何/GDML 检查、drift 读回和全部回归均未完成/未验证。
- 暂停前 dirty 文件为上述 11 个代码/测试文件；本 handoff 一并纳入暂停提交。
  提交只 stage 这些 WIP 文件，不混入 Data、环境或构建产物；提交后须核查工作树干净。
- 据协调检查及本次只读 `ps` 核查，没有本研究活跃计算进程；没有新的事件、安装或输运作业。
- S2c-1/S2c-2/S2d-1 的既有 PASS 保持。S2d-1 有场长程轨迹停滞是独立 gate：
  有场 15 s 超过 569 万步，无场约 0.43 s 完成；不得静默丢弃或借暂停重跑。
- **恢复顺序（不得自动视为任何阶段 PASS）：**
  1. 先审阅并完成 S2e-1 WIP，修正/完成验证后再独立审阅；
  2. 修复 Magboltz `extract_magboltz.py` 失败消费边界：manifest 必须存在、
     `status=RUN_COMPLETE` 且 `returncode=0`、stdout SHA256 必须匹配；
     增加 manifest 缺失和 INCOMPLETE 反例。d489497 其余内容已通过，报告本身不在暂停中修改；
  3. 修复并复审后才评估 Ar/Xe 两个 NMAX=100 点，全 12 点暂不批准；
  4. 保持 S2c/S2d 既有 PASS 和长程有场轨迹 gate；完整 manifest、真实 EOS 适用性、
     其他几何/场力/生产 gate 不因此豁免。

## 任务约定与权威

- 科学范围唯一正文：[PLAN.md](../../studies/energy_resolution/PLAN.md)。
  本 handoff 维护执行状态与 gate，不另建科学方案或第二份执行 handoff。
- 目标：在 PLAN 的理想 ENC-only 模型下，求实验室 98 芯片、13 cm 漂移、
  Am-241 5.486 MeV alpha 的 FWHM 门槛，条件性外推到直径 1.2 m、
  漂移 1.6 m 大场笼 Qββ 双电子的 1% FWHM 目标；不是实测性能结论。
- 最新授权（2026-11-18）：用户已授权按方案分阶段实施和研究运行，
  替代此前“仅评估、不执行”。协调已接受 S0 独立审阅并**明确放行 S1**：
  输运参考、模型与输出合同、文档及机器可读配置架构。
  合同子交付通过后，协调按依赖拆分另行放行 **S2a：仅气体电离参数的有效配置**，
  不消费未知输运/实机几何；S2a PASS 后增放 **S2b：可复现的电离随机流**，
  S2b PASS 后仅增放 **S2c-1：现有电离统计诊断与修正方案**。
  用户另行明确授权 **S1-toolchain-1：Magboltz 工具验证与 Ar/Xe 代表点准备/试算**；
  该输运工具任务与 S2c-1 固定提交审阅并行，不改变 S2c-1 或启动 S2c-2。
  S2c-1 计数修正复审 PASS 后，协调另行放行 **S2c-2：事件级总整数电离与 Eion 权重条件 multinomial 分配**。
  S2c-2 PASS 后，仅增放 **S2d-1：NIEL/Eion 能量口径与 primary/surviving 输出**。
  整体 S1 不因此 PASS。其余 S2/S3、Geant4 pilot
  及正式生产仍未放行，总体运行授权不替代子步骤 gate。
- PLAN 中“当时未执行/不是运行授权”是其建立时的历史事实，原文保持不变。
  用户已接受 PLAN §5.3 的双电子联合朝内条件化建议；不是待实施者任选项。
- 权威主机/用户：`imp-ubuntu` / `wuwenjie`；唯一实施 checkout：
  `/home/wuwenjie/gasTPC`。Mac 的 nvdex wrapper 仅作协调，不是本研究仓库。
  独立 detached 审阅 worktree 位于
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s0-e017e952-20261118/worktree`，
  仅供独立审阅，不是实施、运行或提交研究修改的替代 checkout。

### 角色与逐阶段审阅

- 实施：Kimi 3.1 Pro，`moonshotai-cn/kimi-k3.1-pro`；当前会话
  `ses_e14c9a2aaffem4Y9PHXv2MfDKW`。用户已明确指令当前协调、实施、独立审阅
  均切换为 Kimi 3.1 Pro；本实施会话不另起，不再使用 Sol/Astra/OpenAI 模型。
  历史实施为 Sol 6.1 High；旧实施会话 `ses_e15488ca6ffeior0l0FP8eQzYh`
  因两次 provider ECONNRESET 连接中断后 idle，已由协调停派，历史保留。
  本次失败背景为 OpenAI credit_balance_exhausted，不是科学或代码失败。
- 独立审阅：按用户指令切换为 Kimi 3.1 Pro；原 Astra High 会话
  `ses_e15488ca7ffeEgQOHuj7A0JVGM` 保持不变，S2c-1 尚待其独立审阅。
- 协调与下一阶段放行：Kimi 3.1 Pro，会话 `ses_e15d851bcffeB5XtnCPxYgcf9X`；
  实施者将阶段结果返回协调会话，由其转交审阅并下达下一阶段任务。
- 首条任务的模型绑定曾显示 Astra；更正前仅作只读核查，没有文件写入、
  分支创建或 commit。确认 Sol High 绑定后才开始 S0 写入。
- 不启动其他代理；实施者不能自审通过或自行越过 gate。
  每阶段（S6 每批）均须：提交可审查 commit → 返回协调会话 →
  独立审阅 → 协调会话明确放行。审阅意见及处置回写本文件。
- 所有源代码、配置、文档修改均须 commit；每个逻辑修改保持可审查。
  修正用后续 commit，不 amend/rebase 已供审阅的历史。阶段末无本任务未提交修改。
  **未经新授权不 push/merge**，不强制操作、不自动处理分歧、不覆盖他人改动。

## 固定边界、资源与数据

- 科学约定以 PLAN 全文为准：纯 Ar/Xe，1/10 bar，293.15 K，
  实际 E=75/200/450 V/cm；仅 C++ `IonizationModel` 产生 `n_e`，
  后处理不二次电离/Fano；参数化云扩散与守恒分配，不微观追踪全部电子。
  本轮忽略复合，电子学仅独立 70 e− RMS ENC/通道。
- 单 alpha/e 严格按 +Z 朝内半球立体角均匀。双电子先按参考模型抽联合运动学
  及 4π 整体取向，再拒绝整个候选直到两条 `dz>0`，保存接受率和条件化前后分布；
  不能独立重抽方向、反射入半球或固定角平分线沿 +Z。
- 98 个位置、sensitive/veto 标签与可读通道掩码不可混同；
  旧标签不构成已验证的通道工程事实。无宏观场力的沉积复用只是 PLAN §7.1
  待验证近似，不能作为 field-independent 的已验证物理结论。
- 仅在 Linux 执行分析、测试、项目 Git；不去 IHEP，不创建 Mac 环境、代码镜像、
  worktree 或 SSH mount，不批量复制数据。不改硬件、服务、SSH/代理持久配置。
- 不安装新依赖、不升级环境；缺依赖先报告缺项及最小方案。
  缺输运点不能猜填；气体表计算的阶段授权由协调会话下达。
  本次 S1 已专项授权：仅用现有可运行 Magboltz/Garfield++ 工具先核查代表点的
  版本、配置、统计精度和耗时，再有界生成所需 12 点；不是 Geant4 事件生产。
  首轮预算为累计约 2 小时墙钟窗口、最多 4 个单 CPU 作业并行，
  即至多约 8 CPU·h；先测代表点再决定 12 点安排。
  代表点预测明显超预算时先报告耗时与建议，等待协调决定扩展，
  不以降低物理精度换取预算。缺工具只能检查并提出最小安装/构建方案。
- 数据只写新目录 `/home/wuwenjie/Data/gasTPC-energy-resolution/<run-id>/`；
  原数据、旧研究输出、已交付诊断图与冻结 manifest 不动。
  大数据、波形、环境不入 Git；保留紧凑报告/配置/证据索引及复现身份。
- 后续运行证据预算按 PLAN §10：保存可复用沉积/电离、稀疏通道响应、
  代表事件、汇总表/图/报告、manifest、全部种子和实际配置。
  ENC 扫描不复制相同沉积；失败事件保留计数/原因。此授权不含清理删除。
- 2026-11-18 02:19 +08:00 实机快照：20 个可用 CPU，内存 62 GiB
  （available 60 GiB），`/home/wuwenjie/Data` 所在盘约 1.7 TiB 可用。
  这是容量快照，不是并发配额或生产预算；S5 测量后再提批次资源/统计预算。
- 已确认下列路径存在，但 S0 未加载/运行、未验证其科学可用性：
  Geant4 环境脚本
  `/home/wuwenjie/software/install/geant4/11.4.0-gcc13-release-mt/bin/geant4.sh`，
  可执行文件 `/home/wuwenjie/gasTPC/build/gasTPC`。
  Python 候选 `/home/wuwenjie/nvdex-tpc-readout-analysis/.venv/bin/python`
  仅确认路径存在；后续实际使用前须核查真实解释器与依赖。
- 连接使用单次禁用 SSH 复用的选项：
  `-o BatchMode=yes -o ControlMaster=no -o ControlPath=none -o ConnectTimeout=10`
  `-o ServerAliveInterval=5 -o ServerAliveCountMax=2`。
  不把 Mac 的代理端口套到 Ubuntu；网络状态变化先只读核查。

## 有界阶段与出口

S0 已 PASS；S1-toolchain-1 代表点工具交付待审，数值/实机输入仍 OPEN；S2a/S2b/S2c-1/S2c-2 PASS、S2d-1 待审，
其余 S2 与 S3–S7 未开始。每个子步骤出口仍须独立审阅及协调放行。

| 阶段 | 有界交付 | 待验证出口 |
| --- | --- | --- |
| S0 | 建档、原文 PLAN 入 Git、任务分支、唯一执行 handoff 与短入口 | 仅文档；原文哈希、diff、链接、干净提交与授权/gate 一致 |
| S1 | 输运参考、模型与输出合同；12 点条件/单位/来源及缺项 | 只接受有依据的值；缺项显式阻塞；定义能量、坐标、随机种子与统计口径，不编造参数 |
| S2 | C++ 基础：坐标/P-T-rho、唯一电离与种子、实际配置和输出/能量口径 | 单位/密度一致，能量及 NIEL 口径清楚，种子复现，电离保矩及 step/cuts 收敛证据 |
| S3 | 半球源、双电子发生器及聚焦验证 | 单粒子半球均匀；双电子参考联合分布、4π 取向、整候选拒绝、接受率及条件化前后对照 |
| S4 | 参数化云分配、ENC-only 响应及解析验证 | 电荷守恒、噪声方差、固定 M 解析极限、边界与积分/空间离散/step 收敛 |
| S5 | 代表性每点 500–1000 事件 pilot；资源/效率/统计预算 | 源/能量/读出/计数验证，耗时/内存/存储及接受率，场力复用近似对照，提交正式样本分批建议；通过前不生产 |
| S6 | 分批正式样本；先核心 Q 与 alpha，再扩展能量 | 每批配置、种子、证据索引和报告入 commit；独立审阅后协调决定下一批，保留独立事件数与配对相关 |
| S7 | 外推门槛、敏感性、图表与研究报告 | 两个 Q 的 alpha 门槛及 ENC=70 预测，FWHM/方差/尾部和效率分开，统计与系统敏感性满足 PLAN §10，明确条件性适用范围 |

## S0 执行记录与验证

- 起点及父 revision：`a01d86e4037d9fea4bb089596193201467ade564`；
  执行前 `main`、本地 `origin/main`、`HEAD` 一致，只有未跟踪的 PLAN。
  未 fetch；`origin/main` 指本地已有引用，不冒充实时远端服务器核查。
- 在现有 checkout 从该起点创建本地 `study/energy-resolution`；
  创建前确认同名分支不存在，无 reset、stash 或清理。
- PLAN 原文入 Git，SHA256 保持
  `82e5644d027e29b3c48cf0d8617ff09a5fb82f8f482c6a65172e65d08557c0d9`。
- 新建本 handoff、[研究入口](../../studies/energy_resolution/README.md)，
  [根 README](../../README.md) 只增加研究入口链接；无算法、配置或依赖修改。
- 已读 Mac 协调说明、Linux 全局指令及实际根 README/PLAN；
  仓库不存在项目级 `AGENTS.md`、`CONTEXT.md`、`docs/README.md` 或
  `.codex/status.md`，S0 不为凑模板创建这些文件。
  已读 Linux 共享文档/handoff/long-task/retention 约定、软件工程 handbook
  §1/§6–7 及绘图约定；本阶段不生成图。
- 文档检查：Linux `/usr/bin/python3`（实际 Python 3.12.3）只用于标准库文档检查，
  不作为研究分析环境。已通过：7 个相对文件链接存在、PLAN 原文哈希一致、
  变更仅限上述 4 份文档、`git diff --check` / `git diff --cached --check`；
  在 S0 检查时数据根目录尚不存在。已检查实际 diff，无源码/配置/生成产物混入。
  PLAN 的未来文件清单是计划文本，不要求当前存在；外部参考内容未在 S0 验证。
- 本阶段仅文档，不需运行模拟测试；未编译、未运行 gasTPC/pilot/生产、
  未创建研究数据目录。没有本研究启动的作业、数据或结果。
- S0 审阅 revision 是本 handoff 初次入 Git 的提交，可在仓库执行
  `git log --diff-filter=A -1 --format=%H -- .codex/handoffs/energy-resolution-20261118.md`
  定位；提交后的 SHA、父 revision 和干净状态由阶段回执给出。
  提交仅落在本地任务分支，未 push/merge。

## S1 已采用决定与参考子交付审阅

- Astra High 独立审阅 `3d9fcb7a47af85be6c0ac357f6d8281b8273a2b8` 与
  `df0eadba53bd71ba41b60f9f7408c94f7c23c752`：子交付 **PASS**，无必须修正项。
  协调已接受；这不等于整体 S1 验收或 S2 放行。
- 独立固定 detached 证据根：
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s1-refs-df0eadba-20261118/`，
  其中 `evidence/source-hash-audit.json`、`evidence/contract-checks.json`。
  据协调审阅回执，13 份来源 SHA、12 点 ideal 换算、JSON 缺失值、13 链接、
  双电子接受积分均独立通过。审阅 worktree 仅用于审阅，不替代实施 checkout。
- 协调明确采用：Ar W=26.4 eV/F=0.16，Xe W=22.0 eV/F=0.15；
  气相 F 为计算参考且此处无给定统计误差，共同 W/F 用于 alpha 仍为理想假设。
  旧代码值仅为命名模型对照，非不确定度；S1 不改 C++。
- 协调明确采用 Z=1 理想气体、绝对压强、293.15 K 作为名义 EOS；
  Geant4 材料 rho、N、E/N 与未来 Magboltz 输入须一致。
  真实 EOS 适用性/有依据的 Z 敏感性为限制或后续研究，不增设为 S2 编码前置 gate。
  12 点 vd/CT/CL 仍 OPEN，不从 ideal 换算猜填。
- `environment-discovery.json` 位于 S1 缓存根
  `/home/wuwenjie/Data/gasTPC-energy-resolution/s1-contracts-20261118/`，
  SHA256=`d562d6a59a2710490e2af5b8a686b573d55c4b5d9805ada3d5e45174e86825a7`。
  既有工具缺项不妨碍独立合同工作；不得自行安装或运行 Geant4。

### 合同审阅与实施恢复

- 已采用决定提交 `5b86d3951215665484db77596dc2ee0704157cbf`：
  Astra 独立审阅 **PASS**，无必须修正项；证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s1-adoption-5b86d39-20261118/evidence/adoption-checks.json`。
- [合同](../../studies/energy_resolution/CONTRACTS.md) 提交
  `5b205cc17de90579a412dbfc073839919589a3a8`：Astra 审阅 **NEEDS_FIX**；
  唯一必须修正项是目标 R_FWHM 的分母应为峰位而非均值，其余无必须修正项。
  证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s1-contracts-5b205cc-20261118/evidence/contract-review.json`。
- 合同修复将目标统一为数值半高全宽/E_peak，峰位来自同一选样能谱且
  记录估计方法；alpha 门槛、beta 1% 判断和最终目标外推均用此定义。
  R_sigma=2.355*sigma/mean 仅作独立高斯等效诊断，非高斯时不替代目标。
  修复提交 `7561588898ef2d4c46af903696e8ad7e21420af8` 已获 Astra **PASS**，
  协调已接受，上一轮唯一问题关闭；证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s1-fwhm-7561588-20261118/evidence/fwhm-rereview.json`。
  S1 合同部分通过，整体 S1 数值/工具与实机几何输入仍未闭合。

## S2a：有效 W/F 配置（PASS）

- `4f8567f50b993af0b0218a5d7511da22e8b2c626` 已获 Astra **PASS**，协调接受，无必须修正；
  独立复跑 50 项及 15 个边界、GCC 13.3/Geant4 构建和 invalid-W 实际早退均通过。
  证据：`/home/wuwenjie/Data/gasTPC-energy-resolution/review-s2a-4f8567f-20261118/evidence/review-summary.json`。
- 起点：`7561588898ef2d4c46af903696e8ad7e21420af8`，实施分支干净。
  本次仅 Ar/Xe 已采用 W/F、配置作用域/优先级、校验、实际值/来源及聚焦测试；
  不改 Fano 抽样/种子、密度/几何、发生器、扩散或 ENC。
  协调仅允许纯 C++ 参数测试及必要既有 Geant4 构建，不运行事件样本。
- `GasPropertiesFactory` 的 Ar/Xe W/F 为 26.4/0.16、22.0/0.15，
  bundled Xe `gas.json` 同步；SF6/SeF6 及所有非 W/F 工厂值保留。
  `LoadGasConfiguration` 的返回值直接交给 `IonizationModel`，不再丢弃配置。
- 保留 gas.json → field.json → detector/显式 --config 的逐键覆盖顺序；
  `gas` 选择气体，`gas_name` 只绑定同文件 W/F。异气体层不应用 W/F 且打印原因；
  后层未绑定的 W/F 适用于最终所选气体，同文件两种名称冲突或未知气体明确失败。
  W 必须有限且 >0，F 有限且 >=0（现有高斯公式无上限）；非法值即使被后层覆盖
  或属于异气体层也失败。日志逐项给实际气体、W/F 与来源。
- 兼容/限制：保留数值字符串和缺文件时警告/默认的既有行为；
  解析器仍为一行一键的 flat JSON，不声称完整 JSON 校验。
  通用配置映射保留原始合并值，有效 W/F 以返回 GasProperties/日志为准；
  其它气体参数未新增配置覆盖，旧输运数值不代表本研究 12 点已验证输入。
- 聚焦验证：父版本探针确认旧 Ar=26/.16、Xe=21.9/.17 未满足采用值；
  Linux g++ 13.3.0 以 `-std=c++17 -Wall -Wextra -Wpedantic -Werror`
  编译 [测试](../../tests/test_gas_configuration.cc) 及 ConfigManager/GasProperties/
  GasConfiguration/IonizationModel，50 项检查通过：默认、显式/部分覆盖、
  混合优先级、Xe→Ar 隔离、非法值、未知气体、SF6/SeF6 和非 W/F 回归；复现命令见
  [README](../../README.md#focused-parameter-tests)。
  实际 gasTPC 对 W=0 配置在创建 run manager 前以退出码 1 拒绝，
  `startup-invalid.log` 保存带参数名/来源的错误，不进入 Geant4 事件运行。
  既有 CMake 3.31.11 / Geant4 11.4.0 工程重新配置并以 parallel=2 编译链接成功；
  没有运行 Geant4 事件，Fano 统计/种子及完整输出 schema 不在本次验证范围。
- 紧凑证据目录：
  `/home/wuwenjie/Data/gasTPC-energy-resolution/s2a-effective-gas-20261118-54FuZu/`，
  含测试二进制/小输入、`parameter-tests.log`、`cmake-configure.log`、
  `cmake-build.log` 及 `validation.json`；不是物理生产输出。
- 依赖授权仍 pending：协调只读证据为未发现 gfortran/gfortran-12/13/flang；
  已有 gcc/g++ 13.3.0-6ubuntu2~24.04.1。APT 模拟只新增 gfortran-13、
  gfortran-13-x86-64-linux-gnu、libgfortran-13-dev、libgfortran5，0 升级/0 删除。
  协调已向用户请求该 4 包及用户目录独立 Magboltz 授权，尚未回答；不重复追问，
  该子交付未安装、不生成输运表；本次 S2b 也不增加安装授权。

## S2b：可复现电离随机流（PASS）

- `766931c03c55a9ac3cc9d399d7c7637711a7eb3f` 已获 Astra **PASS**，协调接受，无必须修正；
  独立复跑 111+50 项及 12 个补充、8 个 SplitMix64 向量、G4/电离双向隔离、
  MixMax 边界、实际空宏零事件日志和构建均通过；证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s2b-766931c-20261118/evidence/review-summary.json`。
- 起点：`4f8567f50b993af0b0218a5d7511da22e8b2c626`，实施前分支干净。
  本步仅显式 seed、整数解析/派生、实际日志、种子与序列测试；不改抽样算法、
  几何/密度、源运动学、扩散或 ENC，不运行 Geant4 事件，不推进 S2c。
- `random_seed` 仍为 root/Geant4 输入，默认 12345，合法 1..2147483647；
  `ionization_seed` 可选，合法 0..4294967295。按最终合并键严格解析十进制整数，
  兼容整数数字字符串，不经 double，不允许符号、小数、指数、引号内空白或越界。
  所查旧研究配置及 run_scan 的现用 seed 在合法范围内。
- 缺省电离 seed 用固定 `splitmix64-v1-low32(root)` 派生，完整常量/移位见
  [实现](../../src/RandomSeeds.cc)；root=12345→2849051040，42→803958421。
  显式 ionization_seed 优先；不使用 random_device/std::hash/进程随机性。
  `IonizationModel(gas,seed)` 保存初始 seed，Fano 与 attachment 共享其私有 mt19937；
  main 统一设置 Geant4 seed，PrimaryGeneratorAction 不再重复读取/截断/重设 seed。
  日志从实际 Geant4 引擎及模型读取 seed/引擎名，注明 root 来源和派生/显式规则。
- 纯 C++ [测试](../../tests/test_ionization_seeds.cc) 111 项通过：默认/显式/派生、边界/
  非法整数、同序列/重建复现、不同 seed 的非退化差异、独立引擎、模型复制、
  电离/attachment 接口；既有参数回归 50 项仍通过，均以 GCC 13.3/C++17/-Werror 编译。
  CMake 3.31.11/Geant4 11.4.0 parallel=2 构建通过；两种非法 seed 的实际程序
  均在 run manager 前退出 1。无事件 RNG 探针确认 MixMaxRng 对 1/12345/2147483647
  读回值一致；未生成 Geant4 事件。复现命令/限制见[README](../../README.md#reproducible-random-streams)。
- 证据目录：`/home/wuwenjie/Data/gasTPC-energy-resolution/s2b-ionization-seed-20261118-F3yucX/`，
  含 `seed-tests.log`、`gas-tests.log`、构建日志、`invalid-root.log`、
  `invalid-ionization.log`、`geant4-seed-probe.log`、`validation.json` 及小测试输入/二进制。
  复现只覆盖同二进制/标准库及数学环境、有效气体参数和相同有序调用；
  不承诺跨平台 normal/binomial_distribution 比特相同，不涵盖运行中宏/UI 改种子。
  序列复现不等于 Fano 统计已验证，逐小 step 取整/截断保矩仍留后续独立步骤。
  完整 manifest 留后续输出阶段，必须记 effective GasProperties/seed，而非原始 merged 值。
  本步提交后立即停待 Astra 审阅；S1 数值、Fortran/Magboltz 安装授权及实机输入仍 OPEN。

## S2c-1：现有电离统计诊断与修正方案（PASS）

- `722d97d42083ac5233856c38dad36b939e6e67d5` 已获独立 Kimi **PASS**，计数问题关闭；
  独立复跑、50+111 回归和 CSV hash 均通过，证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s2c1-countfix-722d97d-20261118/evidence/review-summary.json`。
- 独立 Kimi 审阅 `c2c294ae9575c76a33931be4c1b1f7ddc801c78a` 为 **NEEDS_FIX**，
  唯一必须修正项是 MC 调用数多记；证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s2c1-c2c294a-20261118/evidence/review-summary.json`。
  当时仅更正计数；随后 `722d97d42083ac5233856c38dad36b939e6e67d5` 复审 PASS，问题关闭；物理诊断、解析矩和 multinomial 候选不因此改判。
- 起点：`766931c03c55a9ac3cc9d399d7c7637711a7eb3f`，实施前分支干净。
  本步只新增可复用诊断、聚合表、报告及本记录；生产 IonizationModel 抽样算法未改，
  不运行 Geant4 事件，不安装、不做输运，不推进 S2c-2/几何/发生器。
- [诊断程序](../../studies/energy_resolution/tools/diagnose_ionization_moments.cc)
  调用真实当前模型，Ar/Xe 采用 26.4/.16、22.0/.15，attachment=0；
  独立 Gaussian 整数 bin 概率与少量当前模型 MC 对照。
  [报告](../../studies/energy_resolution/diagnostics/ionization-moments-s2c1.md)、
  step/分段/MC/F=0 聚合 CSV 及 metadata 已入 Git；大原始样本不入 Git。
- 覆盖 28 个单 step 案例（0.01–100000 电子均值）、8 个 F=0 案例、
  112 个固定总能量/分段解析行（500、2457.8、2997.9、5486 keV）。
  MC 为 28×20000 单 step + 2气体×2能量×1000事件×(16+1024) 聚合调用，合计 4720000 次模型调用；
  GCC 13.3/C++17/-Werror，运行约 1.30 s，root seed=12345，逐 case seed 在 CSV。
- 量化发现：Ar 单 step mu=0.1 时当前均值 0.000782701、方差/目标=0.04889；
  mu=1 时方差/目标=1.32228；mu=50 时为 1.01042。
  Ar 5486 keV 从 k=1 的方差/目标=1.00000251 到 k=65536 的 1.16417、
  k=262144 的 1.54490，且 k=262144 均值偏差 +6616.93；Xe 500 keV、k=65536
  均值偏差 −6286.09、方差/目标=3.61286。当前模型在这些范围明确不满足目标矩，
  不能以诊断成功或大均值近似代替物理通过。
- 独立积分采用 n=0 的 Phi((0.5-mu)/sigma) 及 n>=1 的半整数 bin；
  12 sigma 截断并输出概率与 N^2 尾界。36 组 MC 均值差异最大 2.381 个标准误、
  方差最大 1.725 个标准误；F=0 非整数均值及 double 半整数边界单列。
  报告明确非负整数均值 mu=m+f 时 Var>=f(1-f)，小 step 不能一般同时无偏和
  任意亚 Poisson Fano，换 seed 不能修复。
- 修正候选仅交审：物理聚合尺度生成总整数电离，再守恒分配；报告给出 multinomial
  分配下的局部方差和 `(F-1)` 相关项，指出总方差正确不等于局部/分割不变性正确。
  另一候选是明确可实现尺度的联合离散局部模型；单次大均值取整仅作对照。
  需协调/独立审阅先决定聚合尺度、局部联合分布和验收口径，再另行授权实现。
- 证据根：`/home/wuwenjie/Data/gasTPC-energy-resolution/s2c1-ionization-moments-20261118-ioXNaZ/`，
  含诊断二进制、日志、CSV、runtime 和 `validation.json`。诊断输出不是物理生产结果；
  S2c-1 提交后立即停待独立 Kimi 审阅，S1 数值、安装授权和实机输入仍 OPEN。

## S2c-2：事件级总整数电离与条件 multinomial 分配（PASS）

- `f93e20fb419f24b45cda1e3ea9d8519a6ea82b27` 已获独立 Kimi **PASS**，无必须修正；
  420086 项、50+111、原始样本总/局部矩、合并/seed/RNG 隔离和低均值非零 abort 均通过；
  证据为 `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s2c2-f93e20f-20261118/evidence/review-summary.json`。
- 起点：`722d97d42083ac5233856c38dad36b939e6e67d5`，实施前分支干净；
  S2c-1 已 PASS，Magboltz d489497 仍在独立审阅，未修改其报告或启动 12 点。
  本步不改几何/密度/发生器/扩散/ENC/输运，不安装、不运行 Geant4 事件。
- `SteppingAction` 只记录沉积和 drift distance；`EventAction` 末尾调用一次
  `IonizationModel::ComputeEventElectrons`，按事件总 Eion 生成整数 N，再以 Eion 权重
  条件 multinomial 分配并回填 surviving。旧 `ComputeElectrons` 仅保留 legacy 诊断，
  生产不再逐 step 调 Fano；后处理不二次抽样。`TPCHit` 仅新增内部 drift 字段，
  primary/surviving 完整输出 schema 留 S2d。
- 正总量沿用一次 Gaussian-round/clamp，声明并强制 `mean>=1000、F*mean>=100、mean>=100*F`
  的精度域，域外明确拒绝；零 Eion/零权重返回零，F=0 非整数均值拒绝。
  域内容差为均值相对 1e-6、方差 0.1% 加最多 6 个 MC 标准误，非严格等矩承诺。
  局部目标为 `mu*p`、`mu*p+(F-1)*mu*p^2` 和 `(F-1)*mu*p_i*p_j`，固定 N 严格守恒。
  其它气体 attachment 在事件分配后按段一次二项存活，Ar/Xe primary=surviving。
- 当前 `GetTotalEnergyDeposit` 仅作 NIEL 分离前接口输入，不是 Eprimary，也不宣称完成
  `Edep_total-NIEL`；S2d 必须替换/核验 Eion 并补有效配置和 primary/surviving manifest。
- [聚焦测试](../../tests/test_event_ionization.cc) 420086 项检查、约 2.17 s：
  Ar 总量 mean=2000.0056、Var=322.0472（目标 2000/320）；Xe=1999.9341/297.9052（目标 300）。
  1/2/4/16/64 段总矩在 MC 误差和声明容差内一致；局部方差 334.5635/448.5989/584.8679
  对目标 332.8/448.8/580，协方差 −99.2477/−171.4957/−252.2482 对目标
  −100.8/−168/−252。固定权重合并分布、零值/非法输入、F=0、attachment、seed replay 和
  G4 隔离均通过。既有 50+111 回归及 Geant4 parallel=2 构建通过，无事件运行。
- [报告](../../studies/energy_resolution/diagnostics/s2c2-event-ionization.md)及三份聚合 CSV、
  metadata 入 Git；原始输出在 `/home/wuwenjie/Data/gasTPC-energy-resolution/s2c2-event-ionization-GVx6r9/`。
  实现后仍待独立 Kimi 审阅，未宣称 S2c-2 通过；完成后立即停下，不推进 S2d。

## S2d-1：NIEL/Eion 能量口径与 primary/surviving 输出（PASS）

- `9cb5d05b612768407bf0b7ba3b8136e4bbec0975` 已获独立 Kimi **PASS**；
  本机 G4Step.hh、CSV、50+111、420086 及构建通过，证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s2d1-9cb5d05-20261118/evidence/review-summary.json`。
  另有独立无场长程 alpha 1 事件/2059 step/3 纯 NIEL 读回通过。
  有场长程事件 15 s 超过 569 万步且低能次级 e- 反复 eIoni，无场约 0.43 s 完成；
  这是后续场力/轨迹复用 gate，不得静默丢弃或重跑掩盖。
- 起点：`f93e20fb419f24b45cda1e3ea9d8519a6ea82b27`，实施前分支干净；
  S2c-2 已 PASS。仅本步能量字段、primary/surviving 输出和读回验证，不改几何/P-T-rho、
  发生器、输运、ENC、完整 manifest 或坐标改造，不启动 12 点。
- `SteppingAction` 使用实际 `GetTotalEnergyDeposit` 与 `GetNonIonizingEnergyDeposit`，
  严格检查有限 `0<=NIEL<=Edep_total`，记录 `Eion=Edep_total-NIEL`，无隐藏容差；
  纯 NIEL step 保留零权重。`EventAction` 仅以逐 hit Eion 进行 W 换算和权重分配，
  零 Eion 事件不耗电离随机流，事件高斯域外拒绝不变。
- `TPCHit`/CSV/ROOT 保留旧总沉积和 surviving 字段，追加 NIEL/Eion/primary；
  `n_e`/ROOT `nElectrons` 仍是 surviving。事件 CSV 追加 `niel_total_keV,eion_total_keV,
  n_e_primary_total,n_e_surviving_total`；summary 增加 primary 及三种能量总量。
  ROOT 增加每 hit NIEL/Eion/primary 和每 event 总量分支，旧分支不清空/重定义。
- [schema 报告](../../studies/energy_resolution/diagnostics/s2d1-energy-schema.md)定义单位、
  兼容列和读回规则；[读回测试](../../tests/check_energy_schema.py)检查 Edep=NIEL+Eion、
  汇总、primary>=surviving 及 Ar/Xe 相等。既有 50+111 和 S2c-2 420086 项回归、
  GCC 13.3/Geant4 parallel=2 构建通过；ROOT_DIR-NOTFOUND，ROOT 运行读回未执行。
- 额外诊断授权仅使用 8 个请求事件：长程 alpha 4 个未完成并单独保留失败现场；
  100 keV alpha 2 个完成、21 step、1 个纯 NIEL step，总量 Edep=201.146、NIEL=13.4636、
  Eion=187.683 keV，primary=surviving=7110；662 keV gamma 2 个完成且无沉积，
  两个 zero-Eion 事件及 -999 sentinel 通过。请求未超过 10，未挑选失败事件。
  证据：`/home/wuwenjie/Data/gasTPC-energy-resolution/s2d1-energy-schema-Eha0C8/`。
- 文本读回最大能量残差 6.3e-5 keV，使用明确打印精度容差 rel=1e-6/abs=1e-3 keV；
  生产 NIEL 检查不容差。attachment 仍只在事件分配后按段一次，primary>=surviving。
  完整 manifest、阳极活性面漂移距离、P/T/rho、全部 primary 运动学和 ROOT 实机读回仍 OPEN。
  本实现待独立 Kimi 审阅，未宣称 S2d-1 通过；完成后立即停下，不推进后续阶段。

## S2e-1：理想 EOS 密度与阳极活性面漂移距离（NEEDS_FIX 已修，待复审）

- 独立复审 `c09af2921d5c73c96666b33b54ed8775ac4bd67b` 另有唯一 ULP 定义问题：
  旧 `4*epsilon*scale` 在 Ar 1 bar 密度上实际接受至 6 步、拒绝第 7 步，并非声明的最多 4 ULP。
  证据：`/home/wuwenjie/Data/gasTPC-energy-resolution/review-s2e1-material-c09af29-20261118/evidence/review-summary.json`
  及 `ulp-probe.log`。其余同名材料身份校验与生产集成通过。
- 本次采用字面实现：从 expected 向 actual 逐次 `nextafter`，最多 4 步到达才接受；
  非有限值、方向/边界不能匹配均拒绝，不以比例容差冒充 ULP。Ar 1 bar 两侧均为
  1–4 步接受、第 5 步拒绝，1 ULP 用例保留，NaN/Inf 拒绝。
  材料测试增至 27 项；生产集成、35、50+111、420086、energy/drift schema 和 G4 构建通过。
  S2e-1 仍未正式 PASS，待独立 Kimi 复审；未运行新事件或 Magboltz 作业。
- 独立审阅 `9cb5d05..f142e28` 为 **NEEDS_FIX**：GDML 预定义同名 ArGas/XeGas 可因
  `GetMaterial` 提前返回而绕过统一 EOS；证据
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s2e1-f142e28-20261118/evidence/review-summary.json`
  及 `gdml-material-review.json`。simple_tpc.gdml 的 XenonGas 不触发该问题，通用边界仍须修。
- 本次仅增加同名材料一致性校验：预存在材料不再直接接受，逐项核对纯元素数、Z、
  NIST 元素质量、构造输入 A、rho、T、绝对 P；不一致抛出 `GasMaterialConflict`，
  新建材料也自检。不同名称历史材料保持兼容，GDML DriftRegion 仍统一赋值批准 EOS。
- API 依据：`GetA()` 是 NIST 元素质量，`GetMassOfMolecule()` 保留构造时 A/Avogadro；
  二者都检查，避免只比较名称或漏掉 GDML A 篡改。浮点比较仅允许最多 4 ULP 的文本/
  单位转换表示差，不是物理容差；压力、密度或温度等任何实质不匹配均拒绝。
- 新增 [材料检查](../../tests/test_material_consistency.cc) 27 项及
  [生产集成检查](../../tests/test_detector_material_conflict.cc)：同名匹配/不匹配、
  不同名称、Z/A/rho/T/P、非法条件和 1 ULP；匹配预存在可构建，错误密度 XeGas 明确拒绝。
  既有 35、50+111、420086、energy/drift schema 与 G4 parallel=2 构建均通过，无新事件。
  证据：`/home/wuwenjie/Data/gasTPC-energy-resolution/s2e1-material-consistency-W0poYu/`。
  S2e-1 其他验证结论保留，整步仍未正式 PASS，待独立 Kimi 复审。
- 用户已明确“现在继续”解除暂停。历史 WIP 为 `e70aa039e1dfe47d2e3ecb98e08f4132274dad96`，
  其父为 `9cb5d05b612768407bf0b7ba3b8136e4bbec0975`；最终审阅应覆盖整个 WIP+修正，
  不把暂停 commit 单独当 PASS。S2c/S2d 既有 PASS 与有场轨迹 gate 保持。
- WIP 问题根因：GDML fixture 写成单行紧凑 JSON，而 ConfigManager 只支持一行一键，
  导致未读入 GDML 模式；此次仅改 fixture 为逐行格式，保留全部拒绝断言。
  新增 DriftGeometry.cc 还需按原项目方式重新 CMake configure 才纳入 glob。
  另将 GDML DriftRegion 材料显式设为同一 EOS，避免 built-in/GDML 密度口径分叉。
- Ar/Xe 采用 Z=1 理想 EOS、绝对 P、T=293.15 K：rho(1/10 bar) 分别为
  Ar 0.00163896982407/0.0163896982407、Xe 0.0053866342523/0.053866342523 g/cm3，
  与已审 reference 一致（比较容差 5e-12，仅末位舍入）；不声称真实 EOS 验证。
- built-in 内表面为 `z_c=-L/2+t_c`、`z_a=+L/2-t_a`，`L_active=L-t_a-t_c`，
  `drift_cm=z_a-z_hit_cm`，严格要求 `0<=drift<=L_active`，越界/非有限值拒绝。
  默认 20 cm/两厚度 0.1 cm 时 z_c=-9.9、z_a=+9.9、L_active=19.8 cm。
  GDML 强制显式 `cathode_active_z_cm/anode_active_z_cm`，缺键/反序/非法数值拒绝，
  不复用不相关圆柱默认几何；其材料也显式设为同一 EOS。
- 每 hit CSV/ROOT 追加 `drift_cm`，旧 edep/NIEL/Eion/primary/surviving 列保持兼容；
  旧研究以 −Z 为读出面未迁移，不声称兼容验证。
- 聚焦验证：35 项 EOS/几何/GDML 检查通过；50+111、420086 项回归及 G4 parallel=2 构建通过。
  1 个无场 100 keV alpha 事件/11 step 完成，drift 范围 9.79197–9.9 cm，
  `tests/check_energy_schema.py --active-length-cm 19.8` 读回通过，primary=surviving。
  请求/完成=1/1，未运行有场长程事件或生产。
- [S2e-1 报告](../../studies/energy_resolution/diagnostics/s2e1-drift-eos.md)；证据：
  `/home/wuwenjie/Data/gasTPC-energy-resolution/s2e1-drift-eos-9sdEDj/`。
  完整 manifest、真实 EOS 适用性、GDML/ROOT 实机读回仍 OPEN；本实现待独立 Kimi 审阅。
- 后续顺序不变：先修复 Magboltz manifest 存在/RUN_COMPLETE/returncode=0/stdout SHA256
  及缺失/INCOMPLETE 反例；复审后才评估两个 NMAX=100 点，全 12 点暂不批准。

## S5 首批 pilot 共享边/顶点接口修正（待独立复审）

- 独立审阅 `602a44d` 仅要求共享边/顶点接口 NEEDS_FIX，其余实际物理证据通过；证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s5-pilot-602a44d-20261119/evidence/shared-boundary-probe.json`。
- `assign_cells` 现在收集最近两个中的所有包含候选并取 min(cell_id)；若均无归属，
  对全部 cell 兜底并同样取 min(cell_id)，覆盖裁切边缘。连续高斯共享边测度为零，
  旧结果未重算、未修改。B/C 共享边归 B、A/B/C 共享顶点归 A、裁切兜底归 A 的回归通过；
  检查由 42 增至 45 项，待独立复审，不恢复 S4-2c。

## S5b Ar 10 bar 配对包容与响应（待独立审阅）

- 六类各 50 个实际 Geant4 事件全部 COMPLETE，仅改气压/密度，宏观场关闭；
  同初始 seed，event 0 运动学一致，后续按 event ID 对照不冒充严格轨迹配对。
  匹配输运提交 `bc317a81a722bca7abd0dc541fadaac5dae44635`，响应不复用 1 bar 参数。
- C/D/E/F 气体全能率由 1 bar 全 0 提高到 44%/28%/28%/24%，平均 Edep 达
  1988.19/2261.07/1888.15/2371.58 keV，但仍未完全包容，不支持 alpha 门槛。
  A/B alpha 全能率均 100%。证据：`/home/wuwenjie/Data/gasTPC-energy-resolution/s5b-ar10bar-XDIhwZ/`。
- 10 bar 区域 OK：A/B=50/50、C=38、D=25、E=50、F=45；M=12.92/107.50/
  475.61/592.88/451.52/566.40。alpha ENC70 RFWHM=0.4037%/0.8620%，
  较 1 bar 的 0.7705%/1.2608% 改善；beta 非全能混合谱仍宽。
- 全部 300 个响应守恒误差为 0；共享边/顶点所有包含 cell 取最小 cell_id，
  46 项检查通过，1 bar summary 逐字节一致。区域 MC qbar 代理限制保留。
  已交付沉积/逃逸、ENC0/70、M/Q/R、配对图和 hash；不扩 500，待独立 Kimi 审阅。

## S5b Ar 10 bar、200 V/cm 输运点（待独立审阅）

- 单点 `s1-magboltz-ar10bar-200Vcm-PAXCyd`：纯 Ar、绝对 10 bar、293.15 K、NMAX=100、单 CPU。
  自动 EFINAL 成功，无替代值/重试/其它点；wall=3663.681 s，末 bin=0、stderr 为空。
- manifest=RUN_COMPLETE，stdout SHA 校验后抽提：vd=0.1553 cm/us，
  CT=1.189674399605466、CL=0.44112482810759535 mm/sqrt(cm)，
  CT/CL 误差 0.4491%/0.4589%。该点仅用于 10 bar ideal pilot，不代表全 12 点闭合。
  证据：`/home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-ar10bar-200Vcm-PAXCyd/`。

## S5 共享顶点最小 ID 再修正（待独立复审）

- `dc24dcb47d47dc399323abb6a1e2e60a61301e45` 独立复审仍为 NEEDS_FIX：
  最近候选给出非最小 ID 后，旧兜底不会继续寻找更小包含 cell。证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s5-boundary-dc24dcb-20261120/evidence/review-summary.json`
  及 `boundary-rereview.json`。
- 本次以 rank 跟踪当前最小 cell_id，后续所有 cell 仅在 ID 更小时替换；不再只处理 assigned<0。
  B/C 共享边归 B、A/B/C 共享顶点归 A、裁切兜底归 A 均保持；
  新增“最近候选 B 已包含、较小 A 不在最近两个但最终归 A”的直接反例通过。
  共 46 项检查通过，旧物理结果未改，待独立复审，不扩展其它任务。

## S5 首批 core pilot：六类各 50 个实际事件（实现待独立审阅）

- 用户要求停止过度工程化；S4-2c 候选裁减立即停止，不再增加验证 gate。
  未完善改动仅以 paused WIP `6f840ef6540f906d911efafcc7cb257879e3b3bd` 保存，未用于 pilot。
  S4-2b `91de95fce4eedfe3fae07ce5e48ba8a18cb3a7a5` 已获独立 Kimi PASS。
- 六类各 50 个实际 Geant4 事件全部 COMPLETE，共 300 个独立事件，宏观场关闭。
  使用 Ar 1 bar/200 V/cm 已审 NMAX100 vd/CT/CL、ideal 98/1200 mm、12 mm cell/mask；
  不等待 12 点或实机 mask，不冒充实机预测。证据：
  `/home/wuwenjie/Data/gasTPC-energy-resolution/s5-core-pilot-65Feod/`。
- 最小后端逐 surviving 电子抽读出面高斯位移，KD-tree+凸 cell 归属，无全 cell 积分/候选裁减；
  区域以无噪声实际计数作 MC qbar 代理，ENC0/70 配对，无二次 Fano。
  全部实际事件守恒误差为 0，40000 电子 multinomial 对照及 42 项检查通过。
- A/B alpha 的区域 OK=23/50、50/50；Rσ ENC70=0.5698%/1.1741%，
  RFWHM ENC70=0.7705%/1.2608%。C/D/E/F 的区域 OK=3/8/2/1，
  平均 Edep=191.5/195.7/402.7/425.7 keV，全能率均 0，逃逸和收集失败主导。
  不支持数值 alpha 门槛；小 N beta 只作条件性诊断，不作最终预测。
- 已交付六张能谱、分辨率/M/条件性图、逐事件响应、配置/种子/hash、报告和结果索引。
  首批待独立 Kimi 审阅后再决定是否扩 500；优先核查电子横向逃逸/源模型和区域效率，
  不再进行候选优化。实机 mask/横向边界、完整输运矩阵和生产 manifest 仍是限制。

## S4-2b：run_steps 到布局/扩散/区域/ENC 的完整离线响应（PASS）

- `91de95fce4eedfe3fae07ce5e48ba8a18cb3a7a5` 已获独立 Kimi **PASS**，协调接受；
  证据为 `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s4-2b-91de95f-20261119/evidence/review-summary.json`。
- 起点：`f900920052524107b842e747c18b4adf33f43008`，实施前工作树干净。
  S4-2a 已获独立 Kimi **PASS** 并由协调接受；证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s4-2a-f900920-20261119/evidence/review-summary.json`。
- 新增 run_response CLI、严格 steps/events/schema/hash/mask 校验、凸布局事件适配、
  完整能量/电荷账本、Ehat 和 offline-only manifest。仅显式 synthetic transport 和既有/合成 CSV；
  不跑新 G4 事件、12 点、正式生产或峰宽外推。大面不裁减候选，不静默丢尾。
- 47 项检查及 9 个反例通过：非等权、零沉积/零 primary、不可达、attachment、共享边、
  hash/mask/重复记录拒绝、同 seed 逐字节重放、事件顺序和双流隔离均通过。
  S3-1 既有 1 事件/15 step：primary=surviving=3453，M=2，Qhat0=3453，
  Ehat0=91.1592 keV，实际守恒误差为 0，重放逐字节一致。
- 大面仅 1 个合成事件/2 step：全部 9271 cell 逐步积分，18542 次 cell 评估、
  6972 次积分评估，约 0.502 s；M=2、Qhat0=1000、Ehat0=26.4 keV，守恒通过。
  这不是完整物理样本吞吐承诺，生产级候选裁减/缓存仍须后续 gate。
- 证据：`/home/wuwenjie/Data/gasTPC-energy-resolution/s4-2b-offline-response-aeRPgP/validation-final3/`。
  S4-1 109、S4-2a 56 及既有回归/读回/构建通过。实机 mask、横向边界、真实输运、
  完整 G4 manifest 和生产仍 OPEN；实现待独立 Kimi 审阅。

## S4-2a：真实 98 位置档案、理想大面与凸多边形积分（PASS）

- `f900920052524107b842e747c18b4adf33f43008` 已获独立 Kimi **PASS**，协调接受；
  56 项、布局重生成/hash、凸积分与掩码均通过。证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s4-2a-f900920-20261119/evidence/review-summary.json`。
- 起点：`94ba912035d97c66f8ce812d338bf558112012a0`，实施前工作树干净。
  S4-1 已获独立 Kimi **PASS** 并由协调接受；证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s4-1-94ba912-20261119/evidence/review-summary.json`。
- 新增显式布局/mask 配置、98 CSV 读取、理想 12 mm 正六边形、1200 mm 内接 4096 边形裁切、
  凸多边形 QUADPACK 高斯积分及机器 schema。role 不推导 readable；mask 必需且带名称/hash。
  不消费 12 点，不跑新 Geant4 事件/生产/峰宽外推，不开始 response 事件集成。
- 56 项检查通过：矩形最大误差 3.33e-16、六边形旋转 2.22e-16、最细网格差 3.17e-8、
  100 万 MC 为 0.437SE，8σ 远尾和容差收敛通过。98 全对 4753、大面相邻 27462 对无重叠。
- 98 为 49 sensitive+49 veto、98 cells，raw/nominal 最大差 0.000487552 mm；
  大面为 9271 cells（420 个裁切边缘），面积覆盖闭合，圆面积缺收 3.921828e-7、
  最大 sag 0.000176482 mm。512/1024/2048/4096 边缺收缩减比约 4。
  两份完整布局在 Data，当前代码重放逐字节一致，Git 仅保留摘要/hash。
- 证据：`/home/wuwenjie/Data/gasTPC-energy-resolution/s4-2a-layout-geometry-3UGFcE/`。
  S4-1 109 项及既有 319932、16、35、50、111、420086、400155、75 项、CSV 读回和构建通过。
  实机 readable mask、98 横向气体边界、真实 NvDEx-100 工程图仍 OPEN；实现待独立 Kimi 审阅。

## S4-1：离线参数化扩散与 ENC 核心响应（合成矩形单元，PASS）

- `94ba912035d97c66f8ce812d338bf558112012a0` 已获独立 Kimi **PASS**，协调接受；
  矩形积分、multinomial、区域/损失/ENC/seed 与无二次 Fano 均通过。证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s4-1-94ba912-20261119/evidence/review-summary.json`。
- 起点：`8079e71fe8f5365ec61eeefbbf364e60abf8f0b1`，实施前工作树干净。
  S3-2 已获独立 Kimi **PASS** 并由协调接受，SampleU 边界关闭；证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s3-2-ufix-8079e71-20261119/evidence/review-summary.json`。
- 本步仅新增合成输运校验、矩形高斯概率、条件 multinomial、逐事件真值区域、互斥损失账本、
  配对 ENC0/70 稀疏响应和测试；不做真实 98/大面布局，不消费未闭合 12 点，
  不跑新 Geant4 事件、DECAY0、S4-2 或正式生产。`synthetic=True` 双重强制。
- 输入仅为已有 primary/surviving、位置和 drift_cm；无第二次 W 换算/Fano。
  σx=σy=CT*sqrt(drift_cm)，CL/vd 不制造无限时间损失；区域只取可读 qbar，
  分母为完整 primary，不可达返回 REGION_UNATTAINABLE，不归一化补回损失。
- 实际 Python 3.12.3/NumPy 2.5.3，SciPy 仅作参考；109 项检查、30000 次 multinomial、
  两种 M 各 16000 个 ENC 事件通过。CDF 最大误差 1.11e-16；固定 M=2 方差
  10048.5195（目标 9800），变 M 方差 7472.2957（目标 7350），所有统计 |z|<=2.880；
  10120 个负带噪通道值保留，区域敏感性 M=3/4/5，所有实际账本严格闭合。
- 既有 319932、16、35、50、111、420086、400155、75 项和 S3-2 当前 CSV schema
  读回、G4 parallel=2 构建通过，无新事件。报告/JSON/CSV 入 Git，大样本仅 Data：
  `/home/wuwenjie/Data/gasTPC-energy-resolution/s4-1-synthetic-response-xD7nZb/`。
  实现待独立 Kimi 审阅，真实布局/掩码/输运、物理离散与 step 收敛、峰宽/外推仍 OPEN。

## S3-2：双电子参考发生器与联合朝内条件化（PASS）

- `8079e71fe8f5365ec61eeefbbf364e60abf8f0b1` 已获独立 Kimi **PASS**，协调接受，
  条件角边界关闭；证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s3-2-ufix-8079e71-20261119/evidence/review-summary.json`。
- 独立审阅 `21e2c308c9303eaeb4f908c7b881973ea43e0006` 为 **NEEDS_FIX**：
  仅条件角数值边界问题。旧级数/舍入使 uniform=0 或极小正值在部分 betaProduct 下
  产生略小于 -1 的 u 并被拒绝，证据为
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s3-2-21e2c30-20261119/evidence/review-summary.json`
  及 `u-boundary-probe.log`、`u-near-boundary-probe.log`。其余 FC、联合分布、条件化和事件输出通过。
- 本次用 `u=(4Y-2-b)/(1+sqrt(1+2b+b^2-4bY))` 的有理形式替代直接近根相减；
  uniform=0 返回 -1、uniform=1 返回 +1，betaProduct 仅限 [0,1]。
  仅当计算超出 [-1,1] 不超过 1e-12 时钳制，真正非法 uniform/betaProduct/非有限值仍拒绝。
- 新增 10 组 betaProduct 的端点、1e-16 下尾连续性、CDF 回代及非法值检查；
  发生器检查由 319876 增至 **319932**。G4 检查 16、35、50+111、420086、S3-1 回归
  和 G4 parallel=2 构建全部通过，无新增事件。修复后仍待独立 Kimi 复审，不开始 S4/生产。
- 新增 `source_mode=bb0nu`，Xe136 Q=2457.8 keV/Zd=56，Se82 Q=2997.9 keV/Zd=36。
  采用轻 Majorana 领先阶：T2=Q-T1、p=sqrt(T(T+2me))、g(T) 与条件角 p(u|T)。
  FC 用 Lanczos log-Gamma 形状，核半径/前因子省略；pE*FC 端点极限为 0，未截软电子。
- T1 梯形 CDF 与条件 u 解析逆 CDF；2048/4096 网格相对差 Xe 9.5e-5、Se 6.5e-5。
  条件化按完整候选抽 T1/u/4π 整体取向，只有 d1_z>0&&d2_z>0 才接受；
  拒绝整候选重抽，不反射/独立重抽/固定角平分线。接受函数 A(T)=1/4-beta1beta2/16。
- 每核素 50000 候选：Xe 解析/MC 接受率 0.197234/0.199180±0.001786，
  Se 0.194913/0.197060±0.001779，均 6SE 内。条件化 T1 方差和方向偏倚验证通过；
  均值可保持 Q/2，但不能声称无偏或每条 z 边缘严格半球均匀。
- 源位置复用 S3-1 z_c+显式 epsilon，两个 e− 共享顶点，T1+T2=Q。
  `*_bb_candidates.csv` 保存全部 candidate_id/accepted/event_id/T1/T2/u/d1/d2，
  拒绝 event_id 为空；`*_primaries.csv` 保存全部 primary，events 追加 primary_count，
  ROOT 添加对应 primary 分支，旧 surviving/edep/n_e 语义不变。
- 2 个无场诊断事件完成、153 step、11 候选/2 接受事件，4 条 primary 均共享 z=-98 mm，
  T1+T2=Q，方向/u 及 candidate/event 关联通过。第二次 bb 生成后 return，修复通用末尾调用
  造成第三 primary 的问题；不挑选失败事件。energy/drift schema 通过。
- [S3-2 报告](../../studies/energy_resolution/diagnostics/s3-2-double-beta.md)及
  [分布证据](../../studies/energy_resolution/diagnostics/s3-2-double-beta-distribution.json)；
  证据 `/home/wuwenjie/Data/gasTPC-energy-resolution/s3-2-double-beta-Vue5Ah/`。
  35、50+111、420086、S3-1 回归和 G4 parallel=2 构建通过；实现待独立 Kimi 审阅。
  不接 DECAY0、完整核修正、完整 manifest、全体积源或正式生产。

## S3-1：阴极中心单粒子半球均匀源（PASS）

- S3-1 `cfbf914b6d74e3a70e7b866ac338fd0982191c6c` 已获独立 Kimi **PASS**；
  证据 `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s3-1-cfbf914-20261119/evidence/review-summary.json`。
- 新增 `source_mode=cathode_hemisphere`，单 alpha/e 从 `(0,0,z_c+epsilon_mm)` 产生；
  必须显式 `source_epsilon_mm` 且 `0<epsilon<active_length_mm`，缺失/非法/边界/未知模式拒绝。
  built-in/GDML 活性面均复用 DriftGeometry，fixed/cone/slit 旧模式兼容。
- 方向严格 `mu=cos(theta_z)~U(0,1)`、`phi~U(0,2*pi)`，+Z 半球，不是 theta 均匀或
  Lambert 加权，无掠角截断；显式按 mu→phi 顺序抽样，避免参数求值顺序影响重放。
- 无事件方向检查 400155 项通过：200000 样本 mu mean=0.500312、variance=0.0830281，
  phi mean=3.13675、variance=3.28712，10×10 分箱 max_bin_z=2.89906<6。
  G4 RNG/配置检查 75 项通过：同 seed 重放、不同 seed、G4 与电离流隔离、
  epsilon/模式边界和 fixed/cone/slit 兼容。
- 1 个无场 100 keV alpha 诊断事件完成，15 step，源位置 `(0,0,-98 mm)`、
  theta=23.41°，primary=surviving=3453；energy/drift schema 通过。
  35、50+111、420086 回归和 G4 parallel=2 构建通过，无其它事件或生产。
- [S3-1 报告](../../studies/energy_resolution/diagnostics/s3-1-cathode-hemisphere.md)及
  [方向聚合](../../studies/energy_resolution/diagnostics/s3-1-direction-summary.json)；
  证据 `/home/wuwenjie/Data/gasTPC-energy-resolution/s3-1-cathode-hemisphere-5ywPeA/`。
  双电子、完整 manifest、真实源层/窗口和正式生产仍属后续 gate；实现待独立 Kimi 审阅。

## S1-toolchain-1-NMAX100：两个授权诊断点（PASS）

- NMAX=100 已获独立 Kimi **PASS**：证据/换算/报告正确，Ar 扩散不确定度留后续传播，
  Xe 不做 brute-force，全 12 点不启动。证据：
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-nmax100-8d80eb9-20261119/evidence/review-summary.json`。
- S2e-1 `81904230e6f65721872b9264c2ff77d3b97614ce` 已 **PASS**，ULP 问题关闭；
  证据 `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s2e1-ulp-8190423-20261119/evidence/review-summary.json`。
  Magboltz manifest 抽提器 `0d886c7` 已 PASS。仅两个 NMAX=100 点获准，未启动其它点或全 12 点。
- Ar 1 bar/200 V/cm 与 Xe 10 bar/75 V/cm（显式 EFINAL=8 eV），均 293.15 K、B=0、
  Z=1 理想 EOS、纯气 100%，NMAX=100=4×10⁹ real collisions；不改 seed、不把同输入复跑
  当独立统计样本。运行器新增显式 `--nmax`（默认仍为 10，NMAX=9 拒绝）。
- 两点均 RUN_COMPLETE/returncode=0、stderr 为空、末 bin=0，manifest/stdout SHA 匹配后抽提。
  Ar wall=3218.759 s、Xe wall=4503.352 s；并行墙钟 4503.353 s，合计约 2.145 CPU·h，
  符合原 2 h/2 单 CPU 限制。证据根：`/home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-nmax100-Zk8b1n/`。
- Ar vd=0.2819 cm/us（0.14%），CT=1.887206（1.3368%）、CL=0.733480（1.3518%）mm/sqrt(cm)，
  仅 vd 达到 0.2% 提案，CT/CL 未达到 1%。Xe vd=0.01708（4.81%）、CT=0.915902（10.8304%）、
  CL=0.908456（11.4553%），全部未达提案；不调整目标伪装通过。
- NMAX100/10 比值：Ar vd/CT/CL=1.00787/1.03574/1.00548，误差比=0.23333/0.41529/0.50688；
  Xe=0.89612/0.91475/0.74581，误差比=0.27965/0.57466/0.44522。`1/sqrt(10)=0.316228`
  仅为参考，同 seed 增大 NMAX 不是独立统计样本，实际误差不严格按缩放下降。
- [NMAX=100 报告](../../studies/energy_resolution/diagnostics/magboltz-nmax100.md)、
  [自包含结果 JSON](../../studies/energy_resolution/diagnostics/magboltz-nmax100-results.json)
  与 [摘要 CSV](../../studies/energy_resolution/diagnostics/magboltz-nmax100-summary.csv)；
  大原始输出仅 Data。结果待独立 Kimi 审阅，未消费到分辨率模型。
- 全 12 点 NMAX=100 粗估约 13 CPU·h，超过原 8 CPU·h 且两点精度未达标，暂不批准。
  后续须先决定代表点精度/更高 NMAX/真正独立 seed 的验收与预算，不启动全矩阵。

## S1-toolchain-1：Magboltz 工具验证与代表点（窄授权，实现待审）

- 独立 Kimi 审阅 `d489497b3b6038855d7784d809189b5240006354` 为 **NEEDS_FIX**，
  唯一必须修正项是抽提器忽略 manifest，可能对缺失/INCOMPLETE 输出误放行；其余工具链、
  数值和报告主体通过。证据：
  `/home/wuwenjie/Data/gasTPC-energy-resolution/review-s1-toolchain1-d489497-20261118/evidence/review-summary.json`
  及 `extractor-boundary-tests.json`。
- 本次仅修复失败消费边界：抽提前强制 manifest 存在且可解析、`status=RUN_COMPLETE`、
  `returncode=0`、stdout 路径对应及实际 SHA256 完全一致；拒绝均返回非零且不写成功文件。
  未修改原始 Data、历史 manifest、有效数值或其他报告结论，不合法化自动能量范围失败。
- 新增 [manifest 边界回归](../../tests/test_magboltz_extractor.py)：2 个有效 Ar/Xe 副本
  数值逐项不变；缺失、损坏、INCOMPLETE/returncode=1、returncode=1、SHA 不匹配、
  stdout 路径不匹配及自动范围失败共 7 个反例均以退出码 2 拒绝。
  证据：`/home/wuwenjie/Data/gasTPC-energy-resolution/extractor-boundary-fix-UP8MfQ/`。
  修复后仍待独立 Kimi 复审，不启动 NMAX=100 或全 12 点。
- 起点：`c2c294ae9575c76a33931be4c1b1f7ddc801c78a`，实施前分支干净；
  S2c-1 固定提交未改，未开始 S2c-2。用户授权的四包安装/官方下载/构建由协调已完成，
  本任务未重复安装、下载或覆盖；没有 sudo 密码或额外依赖操作。
- 工具身份已核验：官方索引 11.21、源 URL `https://magboltz.web.cern.ch/magboltz-11.21.f`，
  源 SHA256 `efa3244aa7c033872864997ee005b50d3732a59080e3957d13be9bf6d9569cbc`，
  102980 行/4480806 bytes；二进制 SHA256
  `4ab883f7cdd44acb032495f56ed274f33c4031ef68a816cb20931efad2f5117a`。
  头部仍写 11.20 的差异已记录。gfortran-13 13.3.0 和四包 dpkg 状态、hello、
  `gfortran-13 -O2 -std=legacy` 构建记录保存在证据目录。
- [准备/运行脚本](../../studies/energy_resolution/tools/magboltz_representative.py)
  使用实际五字段自由格式和完整终止卡；[独立抽提器](../../studies/energy_resolution/tools/extract_magboltz.py)
  重算 vd/D/CT/CL、误差和源内/批准 EOS 数密度。报告及紧凑结果索引：
  [代表点报告](../../studies/energy_resolution/diagnostics/magboltz-s1-toolchain-1.md)、
  [结果索引](../../studies/energy_resolution/diagnostics/magboltz-representative-results.json)。
- 两点均为纯气 100%、293.15 K/20°C、Z=1、B=0、ITHRM=1、NMAX=10=4×10⁸ real collisions。
  Ar 1 bar/200 V/cm 输入 750.061682704170 Torr，Xe 10 bar/75 V/cm 输入
  7500.616827041697 Torr；派生 E/P、E/N、来源和完整输入保存在 `conditions.json`。
- Ar 自动 EFINAL=8 eV 完成：323.296 s，vd=0.2797 cm/us，CT=1.822082791、
  CL=0.729480349 mm/sqrt(cm)，CT/CL 独立误差 3.2190%/2.6669%，末 bin=0；
  原始输出、输入、manifest、stderr 和抽提 JSON 均保存。
- Xe 自动范围先在 0.71 eV 处触发 `WARNING ENERGY OUT OF RANGE`，24.592 s 后 INCOMPLETE，
  返回码虽为 0 但没有输运输出，未消费。仅将 EFINAL 显式改为 8 eV，在新目录完成：
  458.004 s，vd=0.01906 cm/us，CT=1.001258390、CL=1.218086849 mm/sqrt(cm)，
  误差 18.8466%/25.7298%，末 bin=0；大统计误差不满足精确气体表要求。
- Xe 同二进制/输入复跑 457.976 s，stdout 与首次修正运行逐字节一致，SHA256 均为 `39e81e88c9b0877b4533eba2dfa82263a4b629add191daf372e7e8b19ccea0ba`；复跑目录为 `/home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-11.21-Xe-efinal8-repeat-AgzkUs/`。四次作业累计墙钟 1263.868 s，抽提值一致；复现声明不扩展为跨平台保证。
- 证据根：`/home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-11.21-XufDHK/`、
  `/home/wuwenjie/Data/gasTPC-energy-resolution/s1-magboltz-11.21-Xe-efinal8-k5QQ3f/`，
  以及复跑目录（见结果索引）。原始输出/日志/输入/time/hash 保留在 Data，Git 仅含脚本、
  报告和紧凑索引；没有把数值写回 `transport.json` 或分辨率模型。
- 原预算仍是最多 4 个单 CPU、约 2 h/8 CPU·h；本轮实际代表点与复跑总计见索引。
  12 点不能据此自动启动：NMAX=10 的 Ar CT/CL 误差约 3%，Xe 低场约 19–26%，
  需独立审阅决定提高 NMAX/重复样本和预算，先按 12 点清单分批，不宣称完整气体表。
  本提交后立即停待独立 Kimi 审阅；S2c-1 后续复审已 PASS，Magboltz 仍独立待审。

## 已知问题、首个未验证 gate 与接续

- **当前实施出口：S5 边界接口复审及 S5b Ar 10 bar 首批结果独立审阅；S4-2c 已停止，不扩 500。实机 mask/横向边界和完整输运矩阵仍是限制。**
  S1 若有缺失参考/依赖，须完成独立可做部分，以 BLOCKED/部分完成返回，
  不能将缺失值写成 0 或声称完整通过；已审合同允许不消费缺项的 S2a/S2b，
  不代表其它 S2 或物理运行自动获准。
- PLAN §2–3 的 W/F 默认值及配置生效已在 S2a PASS；电离随机流已在 S2b PASS；
  其余风险未在此步修复：阴阳极/读出坐标冲突，P/T/rho 不一致，
  逐 step 取整/截断保矩（S2c-1 已量化，S2c-2 已 PASS），NIEL/Eion 已在 S2d-1 实现待审；
  多初级输出不足、旧扩散及另起 W/F 抽样的后处理入口不可直接复用，
  场力影响沉积复用。
- 12 点输运参考数值、实际小装置横向边界/掩码、发生器参考近似、
  分辨率估计实现、全能条件及容差、实际环境与生产预算仍须相应阶段验证，
  不能把方案、旧研究标签或现有二进制当作验收证据。
- 接续时先重新检查主机/用户、branch/revision/dirty、PLAN 哈希及模型绑定。
  检查是否收到明确下一阶段任务；环境、空闲资源及磁盘状态必须重查。

## 审阅处置（协调会话维护）

- S0 verdict：**PASS**，Astra High 独立审阅；协调已接受，无阻断/必须修正项。
  被审阅 commit：`e017e952f934e239fffc8a89afaf83ed45123da6`，
  父 revision：`a01d86e4037d9fea4bb089596193201467ade564`。
- 依据：协调转交的独立审阅回执确认 4 文档范围、PLAN SHA256、
  7 个相对链接、提交 diff 空白检查、实施与 detached 审阅 checkout 干净均通过。
  S1 接续时再次只读核查：实施分支仍为该 commit，审阅 worktree 为同 commit
  的 detached HEAD，两者均干净。
- 协调决定：放行 S1；不改科学范围，不新增复合、真实电子学或 DECAY0 前置 gate。
  当前 owner：Kimi 3.1 Pro 实施会话，完成 S2d-1 后返回协调转交独立审阅。
  S1 verdict：部分完成（合同 PASS，数值/输入 OPEN）；S2a/S2b/S2c-1/S2c-2 PASS，S2d-1 与 S1-toolchain-1 待审。
