# qupath-quant

一个用于 **WorkBuddy AI** 的用户级技能（Skill）：复用已验证的 **QuPath Groovy 脚本**，对 3DHISTECH `.mrxs` 全片扫描图做组织学定量。

覆盖四种染色：**DAB IHC、HE、免疫荧光（520/570/DAPI）、天狼星红**。

## 功能特点

- **已验证的脚本模板**：
  - `assets/qupath_dab_template.groovy` — DAB IHC 全片定量（693 行，Col1a1 实测跑通 20 张，约 46 秒/张）
  - `assets/qupath_if_quant_template.groovy` — 免疫荧光定量（1053 行，α-SMA 520 / desmin 570 / DAPI，含阈值敏感度扫描）
  - `assets/qupath_if_cellcount_template.groovy` — DAPI 细胞核计数（693 行，去边缘带精确计数）
- **人调阈值，AI 写脚本**：阈值由用户在 QuPath GUI 里目视确定（Create thresholder / Train pixel classifier），AI 负责套模板、批处理、出 QC 图与 CSV。
- **自带 QC**：全片总览图 + 高倍左右对比图（左原图 / 右分类），单张验证通过后再批量。
- **踩坑清单**：Groovy `int/int` 返回 BigDecimal、`getServer()`、`@CompileStatic`、分条读取、掩膜与填洞、被膜带陷阱等。
- **质检与统计提醒**：面积自洽校验、离群点、分母定义对结果的影响、组织面积混杂。

## 安装方法

本仓库根目录即为完整的技能文件夹内容（包含 `SKILL.md`）。

1. 下载本仓库（GitHub 页面 **Code → Download ZIP**，解压）。
2. 把整个 `qupath-quant` 文件夹放到 WorkBuddy 用户技能目录：
   ```
   C:/Users/<你的用户名>/.workbuddy-ai/skills/qupath-quant/
   ```
   确保文件路径为：
   ```
   C:/Users/<你的用户名>/.workbuddy-ai/skills/qupath-quant/SKILL.md
   ```
3. 重启 WorkBuddy AI 使其加载技能。

## 使用方式

在 WorkBuddy 中新建任务对话，直接发送：

> 用 qupath-quant skill 写一个 QuPath 全片定量脚本，DAB 染 Col1a1，统计阳性面积占比和空泡占比

或：

> 用 qupath-quant skill 做免疫荧光定量，520 绿 / 570 红 / DAPI，统计红绿面积占比和平均强度

也可以直接把 `assets/prompt_template.md` 里的模板复制给新会话。

## 仓库结构

```
qupath-quant/
├── SKILL.md                               # 技能入口：触发条件、核心原则、默认参数
├── assets/
│   ├── qupath_dab_template.groovy         # 已验证 DAB 全片定量脚本
│   ├── qupath_if_quant_template.groovy    # 已验证免疫荧光定量脚本
│   ├── qupath_if_cellcount_template.groovy# 已验证 DAPI 细胞核计数脚本
│   └── prompt_template.md                 # 新任务开场指令模板
├── references/
│   ├── workflow.md                        # 标准作业流程（含菜单路径）
│   ├── stains.md                          # 四种染色的参数与脚本改法
│   ├── pitfalls.md                        # Groovy / QuPath 踩坑清单
│   └── qc-and-stats.md                    # 数据质检与统计解读
├── README.md
└── LICENSE
```

## 环境要求

- Windows + WorkBuddy AI
- QuPath 0.5.x / 0.6.x
- `.mrxs` 必须和同名数据文件夹放在一起（`xxx.mrxs` + `xxx/`）

## License

**PolyForm Noncommercial License 1.0.0** — 允许用于科研、教学、个人等非商业用途（可自由使用、修改、分发）；**禁止商业用途**。详见 `LICENSE` 文件。
