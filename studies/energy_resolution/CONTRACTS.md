# 能量分辨率研究：模型与输出合同

**适用范围。** 本文的 1200 mm 大场笼为历史 Ar/Xe 研究配置。当前 ⁸²SeF₆ 双电子计算采用活性直径 890 mm（CDR 推算）、活性漂移 1600 mm、名义读出直径 900 mm 的独立配置，见[几何依据与正式结果](diagnostics/sef6-large-enc.md)。

本文件细化 [PLAN](PLAN.md)，不替代科学方案或宣告实现完成。
授权与阶段出口仅见 [handoff](../../.codex/handoffs/energy-resolution-20261118.md)；
本合同仍须独立审阅，不能据此开始 S2 或生产。
已采用值见 [reference_values.json](config/reference_values.json)，
输运定义见 [transport.md](references/transport.md) 和 [transport.json](config/transport.json)，
源联合分布见 [generator.md](references/generator.md)；不重新决定参考值。

## 1. 固定模型、坐标与读出

- 纯 Ar/Xe；绝对压强 1/10 bar，293.15 K，实际 E=75/200/450 V/cm，B=0。
  名义 EOS 为 Z=1；材料 rho、数密度 N、E/N 与输运输入必须同口径。
  Ar W/F=26.4 eV/0.16，Xe=22.0 eV/0.15；忽略复合，attachment=0。
- 阴极在 −Z、阳极在 +Z，电子向 +Z 漂移。气体侧活性面为 `z_c,z_a`，
  活性漂移长度 `L=z_a-z_c`；铜厚不计入 L，不要求坐标原点另取某一端面。
  实验室 L=130 mm、真实 98 位置；大装置直径 1200 mm、L=1600 mm。
- 每个气体沉积段保存两端；名义扩散起点取段中点，`drift_mm=z_a-z_mid`。
  段须属于活性气体且 `0<=drift_mm<=L`；越界报错，不取绝对值或静默裁剪。
  中点近似须做 step/空间离散收敛检查，不能把所有段设成同一漂移距离。
- 源为 `(0,0,z_c+epsilon_mm)`；epsilon 必须显式配置、位于气体内并做稳定性检查。
  epsilon 数值与验证范围 OPEN，不提供隐藏默认值；小场笼横向气体边界亦 OPEN。
- `cell_id` 对应收集多边形及面积；共享边归属规则确定且唯一，单元不重叠。
  大面用名义 12 mm 理想单元覆盖活性圆面，边缘裁切和铺排身份显式记录；
  这是理想模型，不是已验证工程设计。读出面外为独立损失去向。
- 实验室保留全部 98 位置及原 sensitive/veto 标签；标签不推导可读性。
  `readable_mask[cell_id]` 单独保存及哈希；98 总数不等于 98 sensitive。
  物理收集单元与可读通道分开；不可读单元接收的电荷单列，本轮不用 veto 事件切选。
- 单粒子 `cos(theta_z)~U(0,1), phi~U(0,2*pi)`，不设隐藏掠角截断。
  双电子按参考联合运动学加 4π 整体取向，整候选重抽直到两条 `dz>0`；
  不独立重抽/反射方向，记录条件化前后分布及接受率，不能声称条件化无偏。

## 2. 能量、电离与逃逸口径

- `Eprimary_keV` 为所有 primary 初始动能之和，不含静质量；光子取其能量。
  单 alpha 为 5486 keV，双电子名义总动能为 2457.8/2997.9 keV。
- `Edep_total_keV` 是活性气体内全部 primary/secondary 的总沉积；
  `NIEL_keV` 是相同 step 集合的 Geant4 非电离沉积，是总沉积的子项而非另加项。
  **本研究 W 换算输入定义为 `Eion_keV=Edep_total_keV-NIEL_keV`**，逐段及事件均保留三者。
  这落实 PLAN §3 的显式 NIEL 口径；S2 须核查实际 API/过程统计及 step/cuts 稳定性。
  负值或子项超总量记为无效并诊断，不能静默改成零；NIEL 不是复合损失。
- 仅 C++ `IonizationModel` 生成 `n_e_primary`，给定 Eion 时目标均值为
  `1000*Eion_keV/W_eV`、方差为 F 倍均值；解析检验也必须使用 Eion。
  不把 Eprimary 或未减 NIEL 的 Edep 偷换成该输入；保留两种沉积能供审阅。
- `n_e_surviving` 是 attachment 后、扩散分配前的整数电子数；
  本基线必须等于 `n_e_primary`。既有 `n_e` 只可在身份明确时映射到 surviving。
  后处理不重新 W 换算、Fano 抽样或重复衰减；统计取整/截断保矩由 C++ 验证。
- `Eescape_gas_keV` 记录活性气体边界粒子的净外流能量（出减入），不是累计每次出界。
  保存边界粒子/方向/能量以处理再入；另报气体外沉积、世界逃逸与终止残能。
  能量账本须注明动能/光子能口径及适用的静质量转换或反应项，不能重复计数。
- `field_work_keV` 为 Geant4 场对所有所记带电轨迹做功的有符号和；
  气体子账本另存对应气体内做功。无宏观场力参考模式明确标志且此项为已知零。
  开场后在守恒账本加入做功及上述必要能量项；不能再要求 Edep 等于初始动能。
  漂移电子的参数化输运不向 Eion 补入场能；跨场共用沉积只是待验证近似。

## 3. 最小输出与复现身份

下列为逻辑字段组，不强制某种文件格式；schema/version/单位清单必须随输出保存。
长度 mm，时间 ns，能量 keV，角度 rad，方向余弦无量纲；电荷以电子数 e− 表示。
P 为 bar absolute，T 为 K，E 为 V/cm，W 为 eV，F/Z 无量纲；
rho 为 g/cm³，N 为 cm⁻³，E/P 为 V/(cm bar)，E/N 为 Td（1 Td=10⁻¹⁷ V cm²）。
vd 为 cm/us，CT/CL 为 mm/sqrt(cm)，漂移距离代入扩散公式前转为 cm。
CT 是每个横向笛卡尔分量的系数，`sigma_x=sigma_y=CT*sqrt(drift_cm)`，CL 同理。

- 运行：`schema_version,run_id,config_id,code_revision,dirty_provenance`，
  实际有效配置快照与内容哈希；包括气体/P/T/rho/N/Z/W/F/E/E-P/E-N、场力开关、输运点/来源、
  几何/活性面/epsilon、cell/掩码、容差、区域规则和软件/随机数引擎版本。
  记录的是实际生效配置，不仅是用户请求值；引用的布局/表也有内容身份。
- 随机数：Geant4、电离、扩散分配、ENC 四组独立流的引擎、根种子及派生规则；
  候选发生器若另用流也记录。以 run/event/candidate/响应副本身份确定流，
  保存线程/调度相关策略或必要状态；不能仅给一个未控制电离的 Geant4 seed。
- 候选：`run_id,candidate_id,accepted,event_id`，全部候选的联合能量/夹角/方向；
  拒绝者 event_id 为 null。接受数/总候选数及条件化前后分布可由记录复算。
- primary：每个接受事件的**全部** primary，含 `primary_id,pdg,kinetic_keV`、
  起点、时间、方向；单/双电子模型及核素/Q 身份明确，不能只输出第一条。
- 沉积段：`event_id,track_id,parent_id,step_id,pdg`、两端/时间/长度、
  三个沉积能字段、`n_e_primary,n_e_surviving,drift_mm` 和材料/区域身份。
- 事件：初级粒子数、step 数、全部能量账本与电子数和；无沉积事件也有一行。
  响应关联原事件及 response_id，保存 cell 的期望/实际无噪声电荷、所选掩码、
  M、各损失去向、ENC、噪声和、无噪声/有噪声总电荷与选择原因。
- 完整性：请求/生成/接受/完成/失败/拒绝计数，输出分片/事件数及内容 manifest；
  逐事件/运行状态区分 COMPLETE、INCOMPLETE、INVALID 和物理选择失败。
  缺值用 null 加 OPEN/原因，非可空格式应拒读；未知不 fallback 为 0。
  不完整或无效记录不能无声进入峰宽统计；合法零沉积不是损坏数据。

## 4. 真值选择、守恒分配与 ENC

- 气体全能选择只用真值能量账本：无场且账本闭合时要求
  `abs(Edep_total-Eprimary)<=tol_E_abs_keV+tol_E_rel*Eprimary`，同时核查逃逸。
  开场对照须用含 field_work 的完整账本另定义选择并标记，不套无场公式。
  收集选择要求 `(面外+不可读+attachment实际损失)/sum(n_e_primary)<=tol_collection_fraction`；
  区域截取损失另报，不混入此物理收集率；两类接受率分开报告，零分母标记未定义。
  容差须显式配置、远小于目标峰宽并做敏感性检查；数值/验证范围 OPEN。
  不按带噪声重建峰附近的紧能量窗挑选事件。
- 每段用已知 surviving 电子数及积分概率做守恒计数分配（如多项分配）。
  `sum(所有cell实际电荷)+面外实际损失=sum(n_e_surviving)`；
  不可读损失属于 cell 和中的独立子集，不能再重复加一次。
  attachment 损失为 primary−surviving，本基线为零；不造时间窗损失。
- 以 `qbar_i=sum_step(n_e_surviving*p_step,i)` 定义噪声前期望电荷；
  按可读 cell 的 qbar 降序、同值按 cell_id 排序，取达到目标的最小前缀。
  目标为完整生成电荷 `sum(n_e_primary)` 的 f=99.99%，不是面内电荷的 99.99%；
  另做 f=99.9%/99.999% 敏感性；零生成电荷时比例未定义且不进入峰统计。
- 若全部可读 cell 仍不能达到目标，标记 REGION_UNATTAINABLE 并报告效率，
  不归一化补回面外/不可读电荷，也不把它默认为成功收集。
  保存期望与实际保留比例、面外/不可读/未选可读损失；它们互斥计账。
  这是模拟真值辅助的理想区域，不代表实验已有同等识别能力。
- 每个所选通道每事件仅加一次独立 `Normal(0,70^2)` e− 噪声；
  不按 step/电子/time-bin 重复加，不裁剪负值，不再按带噪声幅值筛通道。
  ENC=0/70 使用同一物理事件、同一无噪声分配、同一预选掩码；记录配对身份。
  `Qhat=sum_selected(q_i+noise_i)`，`Ehat_keV=W_eV*Qhat/1000`；
  固定 M 的 ENC 方差为 `M*70^2` e−²，变 M 总体用 E[M]，不再补失电荷。

## 5. 宽度、误差与条件性外推

- `R_sigma=2.355*sigma(Ehat)/mean(Ehat)` 是所述选样分布的高斯等效相对宽度；
  sigma/mean 与拟合峰核宽度分别标记，不用拟合核宽代替总体方差。
  R_sigma 是独立诊断，非高斯时不得替代分辨率目标。
  真实 `R_FWHM=数值半高全宽/E_peak`；E_peak 来自同一选样能谱，
  明确记录峰位估计方法及半高全宽算法/区间。
  alpha 门槛、beta 的 1% 判断及最终目标外推均使用此 R_FWHM 定义。
  多峰或半高交点不唯一时标记未定义，不强报高斯值。
- 同报均值偏移、尾部定义/比例、气体全能率、收集率及最终选择效率与分母计数。
  不同选择/损失条件的窄峰不能冒充全样本性能；真实 FWHM 不必遵守方差加法。
- 对独立物理事件 bootstrap 给区间；共用轨迹的输运/ENC 扫描按事件成组配对重采样，
  保留相关性。一次轨迹重复加噪不增加独立事件数；记录 N_independent 与响应副本数。
- 解析 `Var(Ehat_keV)=F*W_keV*Eion_keV+W_keV^2*M*s^2`，其中 `W_keV=W_eV/1000`，
  s 为 ENC 的电子数 RMS；该式仅用于固定 Eion、完整收集的极限；
  损失/能量混合/变掩码须用完整响应。ENC=0/70 在固定事件与掩码规则下建立
  `R_sigma^2=B+A*s^2` 的条件映射，真实 FWHM 外推另由最终谱数值核验。
- alpha→双电子只迁移已定义的噪声/收集响应，明确几何、气体、能量及源条件；
  未知源展宽、复合等不能当作可迁移 ENC。若按同一目标宽度定义，零噪声 beta 已超过 1%，
  则仅改善 ENC 可无可行 alpha 门槛；不预先承诺一个 alpha 百分比。

## 6. OPEN 与阻塞边界

- **阻塞数值物理预测，不阻塞接口编码**：12 点 vd/CT/CL 及来源/误差仍缺；
  已查位置未找到 Magboltz/gfortran，不能猜填、安装或把 null 当零输运。
- **阻塞相应几何/选样的物理验收，不阻塞显式接口编码**：实验室横向边界、
  真实可读掩码、epsilon 数值/稳定范围、全能与收集容差及其验证范围未闭合。
- **须在后续授权阶段验证**：NIEL/API 与电离保矩、能量账本、step/积分收敛、
  场力关闭时沉积复用的精度、统计估计与源条件化；本合同不冒充测试证据。
- **非基础编码前置 gate**：真实 EOS 适用性及有依据的 Z 敏感性；名义 Z=1 已采用。
  S1 整体独立审阅/协调放行仍未完成；缺项显式阻断消费它的运行，不阻断定义接口。

## Key insight

电离生成一次；损失分账不补回；真值选样、响应宽度和效率必须一起交付。
