# 新任务开场指令模板（复制到新会话）

把下面的 `【】` 换成实际内容。新会话会加载 `qupath-quant` skill，自动参考已验证的脚本与踩坑。

---

```
用 qupath-quant skill 帮我写一个 QuPath 全片定量脚本。

## 样本
- 格式：3DHISTECH .mrxs，共【N】张
- 染色：【DAB IHC（Col1a1）/ HE / 免疫荧光 520绿·570红·DAPI蓝 / 天狼星红】
- 像素尺寸：0.2210 µm/px（40×）

## 要统计的指标
1. 【红色阳性面积占比】
2. 【绿色阳性面积占比】
3. 【红色平均染色强度】
4. 【绿色平均染色强度】

## 分工
- 我在 QuPath 里用 Classify → Pixel classification → Create thresholder / Train pixel classifier 调阈值，把参数发你
- 你写 Groovy 脚本，批量处理整个 project，输出 CSV 和 QC 图

## 先问我这 4 个问题（不要猜）
1. 图像是独立荧光通道还是 RGB 合成？通道顺序、位深？
2. 面积占比的分母是什么（整幅图 / DAPI / 组织轮廓）？
3. 平均强度算全区域还是仅阳性？要不要扣背景？
4. 分类器参数我该给你 JSON 路径还是手抄数字？

## 参考
- 已验证模板：qupath-quant 的 assets/qupath_dab_template.groovy
- 染色改法：references/stains.md
- 踩坑：references/pitfalls.md

## 流程
先单张验证（CURRENT_ONLY=true，看 QC 对比图），确认后再批量。
我不是程序员，每步给我菜单路径。
```
