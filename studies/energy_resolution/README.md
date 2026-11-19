# 能量分辨率研究入口

- [PLAN.md](PLAN.md)：唯一科学方案正文；保留规划时的历史状态，不代表结果。
- [CONTRACTS.md](CONTRACTS.md)：已独立审阅通过的模型与输出合同，不是物理运行验收。
- [S2c-1 电离统计诊断](diagnostics/ionization-moments-s2c1.md)：现有 round/clamp
  的理论矩、step 分割影响、MC 对照和待审修正候选；不是修正实现。
- [S1-toolchain-1 Magboltz 代表点](diagnostics/magboltz-s1-toolchain-1.md)：工具身份、
  Ar/Xe 试算、输入格式修正和输运单位核对；抽提前要求 manifest=RUN_COMPLETE、returncode=0、stdout 路径/SHA256 一致；不是完整 12 点气体表。
- [S2c-2 事件级电离](diagnostics/s2c2-event-ionization.md)：总整数电离、条件分配、
  局部矩/协方差和分段不变性验证；PASS。
- [S2d-1 NIEL/Eion 输出](diagnostics/s2d1-energy-schema.md)：能量子项、primary/surviving
  schema、Geant4 诊断事件和 CSV 读回；PASS。
- [S2e-1 EOS 与阳极漂移](diagnostics/s2e1-drift-eos.md)：理想密度、活性面、drift_cm、GDML 配置及无场读回；同名材料需 Z/A/rho/T/P 一致；字面最多 4 次 nextafter 边界已修，待复审。
- [S3-1 阴极中心半球源](diagnostics/s3-1-cathode-hemisphere.md)：单粒子均匀方向、epsilon、seed 与源位置验证；PASS。
- [S3-2 双电子发生器](diagnostics/s3-2-double-beta.md)：参考运动学、联合朝内条件化、全部候选与 primary；条件角边界关闭，PASS。
- [S4-1 合成扩散与 ENC 核心](diagnostics/s4-1-synthetic-response.md)：矩形概率、守恒分配、真值区域、互斥损失与配对 ENC0/70；PASS。
- [S4-2a 理想布局与凸积分](diagnostics/s4-2a-layout-geometry.md)：98 位置档案、显式 mask、1200 mm 理想裁切及凸多边形高斯积分；[机器 schema](references/layout.md)；PASS。
- [S4-2b 完整离线响应](diagnostics/s4-2b-offline-response.md)：run_steps/events 到布局、扩散、区域与配对 ENC；[CLI/manifest schema](references/response.md)；PASS。
- [S5 首批 core pilot](diagnostics/s5-core-pilot.md)：六类各 50 个实际事件、电子级最小响应、能谱/效率/分辨率和条件性结论；[运行约定](references/core-pilot.md)；待独立审阅。
- [S5b Ar 10 bar 配对 pilot](diagnostics/s5b-ar10bar.md)：单点 NMAX100 输运、六类各 50 个沉积/包容、ENC0/70 与 1 bar 对照；待独立审阅。
- [执行 handoff](../../.codex/handoffs/energy-resolution-20261118.md)：
  最新授权、角色、阶段 gate、验证记录和下一步的唯一维护入口。
- [S2a 聚焦参数测试](../../README.md#focused-parameter-tests)：纯 C++ 配置/电离参数验证，
  不运行 Geant4 事件。

S0 与 S1 合同子交付已 PASS；S1 数值/工具及实机几何输入仍 OPEN，整体未通过。
S2a/S2b/S2c-1/S2c-2/S2d-1/S2e-1 已 PASS；NMAX=100 两点诊断 PASS；S3-1/S3-2/S4-1/S4-2a/S4-2b PASS；S4-2c 已停止；S5 边界接口与 S5b Ar 10 bar 首批结果待独立审阅，全 12 点未批准。
其余 S2 及物理运行未放行；seed 约定见[根 README](../../README.md#reproducible-random-streams)。
唯一实施 checkout 为 `imp-ubuntu:/home/wuwenjie/gasTPC`，独立审阅 worktree 不用于实施。
未来数据使用 `/home/wuwenjie/Data/gasTPC-energy-resolution/<run-id>/`；
本目录不存放大数据、环境或波形，实际运行命令待实现后提供。
