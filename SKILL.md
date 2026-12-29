---
name: qupath-quant
description: 'QuPath 全片组织学定量（DAB IHC、HE、免疫荧光 520/570/DAPI、天狼星红）。This skill should be used when users ask for QuPath 定量、IHC 阳性面积占比、免疫荧光面积占比与平均强度、HE 空泡或实质面积、天狼星红胶原面积分数，或需要复用已验证的 Groovy 批处理脚本、阈值校准流程与 QC 方法。内含可复用的 .mrxs 批处理脚本模板、QuPath/Groovy 踩坑清单与统计解读注意事项。'
description_zh: "复用已验证的 QuPath Groovy 批处理脚本与阈值校准流程，做 DAB/HE/免疫荧光/天狼星红全片定量"
agent_created: true
---

# QuPath 全片组织学定量

## 何时用

用户提出以下任一需求时触发：

- QuPath 全片定量、批处理 .mrxs
- DAB IHC 阳性面积占比、胶原面积分数
- 免疫荧光（520/570/DAPI 等）面积占比与平均染色强度
- HE 空泡/实质面积、脂肪变定量
- 天狼星红胶原面积分数（CPA）
- 复用之前的 Groovy 脚本或阈值

## 核心原则（硬性，不可违反）

1. **人调阈值，AI 写脚本**。阈值必须由用户在 QuPath GUI（`Classify → Pixel classification → Create thresholder` 或 `Train pixel classifier`）目视确定后提供。AI 不得自己猜阈值，也不得拿默认值直接出最终结果。
2. **先单张、后批量**。模板里 `CURRENT_ONLY = true` 先跑一张，看 QC 图确认后才改 `false`。
3. **必须有 QC 图**：全片总览 + 高倍左右对比（左原图 / 右分类）。这是用户判断阈值对错的唯一手段。
4. **结果先算、先打印，诊断信息全部包在 try/catch 里**。计时/日志的异常绝不能影响数据。
5. **不改动用户原始图像**。脚本只读打开 `.mrxs`。
6. **涉及删除/移动文件只给清单和命令，不自行执行**（用户全局规则）。

## 标准流程

1. **先问清 4 件事**（不要猜）：
   - 染色类型（DAB / HE / 荧光 / 天狼星红）
   - 图像结构：独立通道还是 RGB 合成？位深？通道顺序？
   - **面积占比的分母是什么**（明场=组织轮廓；荧光常见是整幅图 / DAPI / 自荧光）
   - 平均强度怎么算（全区域 / 仅阳性 / 是否扣背景）
2. **让用户建 project 并在 GUI 调阈值**。提醒：thresholder 里的 Resolution 必须和脚本分析分辨率一致；分类器优先 `Save` 成 JSON 给路径，其次手抄数值。
3. **从 `assets/qupath_dab_template.groovy` 复制改参数**，按 `references/stains.md` 改分类逻辑。
4. **单张跑 → 看 QC → 调 → 定稿**。
5. **`CURRENT_ONLY = false` 批量**。
6. **跑完质检**，见 `references/qc-and-stats.md`。

## 资源地图

| 文件 | 用途 |
|---|---|
| `assets/qupath_dab_template.groovy` | 已验证的 DAB IHC 全片定量脚本（693 行，含批处理、QC 图、计时、异常处理） |
| `assets/qupath_if_quant_template.groovy` | 已验证的免疫荧光定量脚本（1053 行，α-SMA 520 / desmin 570 / DAPI，含阈值敏感度扫描、背景中位数、去边缘带） |
| `assets/qupath_if_cellcount_template.groovy` | 已验证的 DAPI 细胞核计数脚本（693 行，含去边缘带精确计数） |
| `assets/prompt_template.md` | 新任务开场指令模板（可复制给新会话） |
| `references/workflow.md` | 详细操作步骤、给用户的菜单路径、QC 循环 |
| `references/stains.md` | 四种染色的参数与脚本改法 |
| `references/pitfalls.md` | Groovy / QuPath 踩坑清单与性能数据 |
| `references/qc-and-stats.md` | 数据质检与统计解读注意事项 |

## 已验证的 DAB 默认参数（Col1a1，40×，0.2210 µm/px）

| 参数 | 值 | 含义 |
|---|---|---|
| `WORK_DS` | 2.0 | 分析 0.442 µm/px（与用户调阈值时一致） |
| `MASK_DS` | 32.0 | 组织掩膜 7 µm/px |
| `DAB_MIN` | 0.08 | DAB 通道阈值（Create thresholder） |
| `WHITE_AVG_MIN` | 245 | RGB 平均 ≥245 判空白 |
| `BG_MIN` | 246 | 三通道全 ≥246 才算玻片 |
| `BG_EDGE` | 252 | 边界逐像素判玻片 |
| `STRIP_ROWS` | 1024 | 分条读取行数 |

指标：`pos_frac = pos / tissue`（分母含组织内空泡），`clear_frac = clear / tissue`。
单张耗时约 46 秒（轮廓 18 + 主分析 24 + 局部图 4）。

## 踩坑速查（详见 references/pitfalls.md）

- Groovy `int / int` 返回 **BigDecimal**，`String.format("%d", x/1000)` 会抛异常并带崩整张结果
- `ImageData` 用 **`getServer()`**，没有 `getImageServer()`
- 内层像素循环必须 **`@CompileStatic`**
- 大图必须**分条读取**，否则内存爆
- `.mrxs` 必须和同名数据文件夹放一起
- 组织掩膜不能用"平均 ≥ 空白阈值"判玻片（会吃掉淡染组织）
- 被膜带（边缘 20 µm）不可靠，建议放弃；主指标不受影响
- QuPath project **不复制原图**，只存绝对路径

## 交付时

- 给用户的每条指令写清**菜单路径**（英文原文 + 中文说明）
- 提醒先关掉占用 CSV 的 Excel
- 跑完给出质检结论和统计建议，不要只丢数字
