# GSB-SOLO-155-20 · Line doublet ledger 工单工作目录

本目录是「同一串曝光拍齐甲/乙两组样」工单的求解与留痕。所有数值由脚本
从题设常数与 PrismBench 实读 PB-4 帧算出，可复跑。

## 交付物

- `/workspace/LINE-DOUBLET-WORK-ORDER.md` —— **中文工单卡（主交付）**：拍序、
  每拍残荷预测、六序枚举、发布决定、闭光反推、Verify 闸门、finding ID。
- `work_order.json` —— 机读原单（stage1，永不被后续核验改写）。
- `workorder_solver.py` —— 精确分数（`fractions.Fraction`）排程/残荷枚举器与
  闭光反推公式；`python3 workorder_solver.py` 打印全部六序轨迹。
- `order_evaluation.json` —— 六序完整评估结果。
- `read_pb4.py` —— 直接调用 PrismBench 工具处理器实读 PB-4（双峰/通量/暗场）。
- `save_findings.py` —— 通过本地工作台 HTTP API 创建 PB-4 survey、保存 6 个
  finding 与 2 个原位 spot、写入 note 评审；留痕 `saved_findings.json`。
- `build_work_order.py` —— 由求解结果 + `saved_findings.json` 重新生成
  `work_order.json` 与工单 Markdown。
- `verify_closed.py` —— 收片后用两张闭光图实际原读 + 实际拍序核原单：
  - `python3 verify_closed.py --readings <闭光读数.json>`
  - 支持 `--closed-image-1/--closed-image-2` 直接读 PNG 原绿码；
  - 报告写入 `verification_reports/`（每次新文件，不改原单）。
  - `--selftest` 用合成数据走通全闸门（报告显式标注 synthetic）。
- `verification_reports/stage1_closed_pending.json` —— 当前真实状态：闭光读数
  缺失，闸门禁止 Verify。
- `frames/` —— 从工作台合成帧导出的 PNG 与局部放大、UI 冒烟截图。
- `server.log` —— 本地 PrismBench 服务日志。

## 工作台状态

- 服务：`PRISMBENCH_DATA=/workspace/data PRISMBENCH_PORT=8205 python3 -m prismbench.web`
  （绑定 127.0.0.1；当前已在后台运行，健康检查 `/health`）。
- Survey `6ee5c17a3926496c86197ef5b589b47d`（Lamp PB-4 · Synthetic slit exposures）。
- 工单锚定 doublet finding `2e5fcc2ff93f45039fc04d0d67bb1b01`
  （guidance [257,142]，reproduce match=True，评审状态 `note`，**未 Verify**）。

## 下一证据轮次（收片）需要的输入

1. 标定照：残荷「格」↔ 原绿码 ↔ 已标线性格数 的对应（填入
   `work_order.json` 的 `calibration_mapping_card` 或给 verify_closed 的
   `calibration.codes_per_grid`）。
2. 两张连续闭光图在 P_A=(281,142)、P_B=(348,142) 同格的原绿读 g1/g2
   （或读数 JSON）。
3. 实际各拍回照与次序（在 Line flux check 选回锚定工单 finding）。
核验通过前不提交 verified 评审；任一闭光位拼不成非负黑底+半衰即报不符。
