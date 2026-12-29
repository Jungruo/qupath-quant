# Groovy / QuPath 踩坑清单（全部是实际踩过的）

## 语言层

### 1. `int / int` 返回 BigDecimal

Groovy 的 `/` 永远返回 BigDecimal。`String.format("%d", x / 1000)` 会抛
`IllegalFormatConversionException: d != java.math.BigDecimal`，**而且会把整张片子的结果带崩**。

```groovy
// 错
String.format("%d s", tMask / 1000)
// 对
String.format("%d s", (long) (tMask / 1000.0))
// 或
tMask.intdiv(1000)
```

同一个坑：`ms / 2`、`xs.size() / 2`、`xx / 4` 作为**方法参数**时也会变成 BigDecimal。

### 2. 诊断输出必须放在结果之后

先算好、先打印结果行，再把计时/日志包进 `try/catch`：

```groovy
String f = String.format(...)
println "  结果：${f}"
try { ...计时打印... } catch (Throwable ignore) { }
return f
```

### 3. 闭包/动态派发拖慢内层循环

9 亿像素的循环，不编译 129 秒，`@CompileStatic` 后 24 秒。热循环方法必须加：

```groovy
@groovy.transform.CompileStatic
long[] classifyStrip(int[] p, int ww, ...) { ... }
```

注意：`@CompileStatic` 方法里不要调未静态编译的方法；参数全部传基本类型/数组。

## QuPath API

### 4. `ImageData` 用 `getServer()`

没有 `getImageServer()` 这个方法，会抛 MissingMethodException。

### 5. `RegionRequest` 与分条读取

```groovy
server.readRegion(RegionRequest.createInstance(server.getPath(), WORK_DS, 0, y0, W, hh))
```

大图必须分条（模板 `STRIP_ROWS = 1024`），一次读整幅会 OOM。

### 6. `.mrxs` 必须和同名文件夹在一起

`xxx.mrxs` + `xxx/`（Index.dat、Data0000.dat…）。索引文件很小，数据在文件夹里。缺文件夹打不开。

### 7. QuPath project 不复制原图

`project.qpproj` 只存绝对路径。移动原图会导致项目显示图片丢失。删除项目不影响原图。

### 8. 中断脚本

**不要关脚本编辑器窗口**——关了就没停止按钮了（后台还在跑，且 Automate 入口被锁）。正确做法：点编辑器里变成方块的停止按钮；实在不行任务管理器结束 QuPath 进程（原图只读，不会损坏；CSV 只在最后写）。

## 图像处理

### 9. 组织掩膜不能用"平均 ≥ 空白阈值"判玻片

会把淡染的包膜下组织整片排除（实测切掉约 50 µm）。正确做法：
- 粗网格判玻片用**更严格**的条件（三通道都 ≥246）
- 空白/空泡用平均 ≥245
- 泛洪从四边出发，**走不到的白色区域 = 被包住的空泡**，算组织内部
- 掩膜 7 µm/px + 3×3 中值滤波去碎块

### 10. 被膜带（边缘 20 µm）不可靠

包膜下组织极淡，掩膜边界不可靠；且腐蚀不能用逐像素分类结果（淡染区麻点会让腐蚀失效，整片被当成边界）。**默认放弃这个指标**，主指标（面积占比）不受影响。被膜理论贡献约 0.75–1.1% 组织面积，组间差仅约 0.37 个百分点。

### 11. 分辨率必须和用户调阈值时一致

用户在 0.44 µm/px 调的阈值，不能直接搬到 0.88 µm/px 用（降采样稀释信号，漏检淡染纤维）。分析分辨率默认 `WORK_DS = 2.0`。

### 12. 性能实测（单张 65024×56576，9.2 亿像素）

| 阶段 | 耗时 |
|---|---|
| 组织轮廓（7 µm 掩膜） | ~18 s |
| 主分析（0.44 µm/px） | ~24 s |
| 局部图 | ~4 s |
| 合计 | ~46 s |

内存上限 4 GB 足够。读图合计约 13 s，不是瓶颈。

## 输出

### 13. CSV 要带 UTF-8 BOM

`csv.setText("\uFEFF" + lines.join("\n") + "\n", "UTF-8")`，否则 Excel 中文乱码。

### 14. 跑之前提醒用户关 Excel

CSV 被占用时写入失败。

### 15. 结果自洽校验

`pos + clear + paren` 必须精确等于 `tissue`。不等就是漏读/多读，先查这个。
