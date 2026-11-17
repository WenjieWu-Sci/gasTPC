# 能量分辨率研究入口

- [PLAN.md](PLAN.md)：唯一科学方案正文；保留规划时的历史状态，不代表结果。
- [CONTRACTS.md](CONTRACTS.md)：已独立审阅通过的模型与输出合同，不是物理运行验收。
- [执行 handoff](../../.codex/handoffs/energy-resolution-20261118.md)：
  最新授权、角色、阶段 gate、验证记录和下一步的唯一维护入口。
- [S2a 聚焦参数测试](../../README.md#focused-parameter-tests)：纯 C++ 配置/电离参数验证，
  不运行 Geant4 事件。

S0 与 S1 合同子交付已 PASS；S1 数值/工具及实机几何输入仍 OPEN，整体未通过。
S2a 有效 W/F 配置已 PASS；协调仅增放 S2b 可复现电离随机流，本次实现待 Astra 审阅。
其余 S2 及物理运行未放行；seed 约定见[根 README](../../README.md#reproducible-random-streams)。
唯一实施 checkout 为 `imp-ubuntu:/home/wuwenjie/gasTPC`，独立审阅 worktree 不用于实施。
未来数据使用 `/home/wuwenjie/Data/gasTPC-energy-resolution/<run-id>/`；
本目录不存放大数据、环境或波形，实际运行命令待实现后提供。
