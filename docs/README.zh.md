# Eclipsing Beats — 食双星节拍

黑暗中成对起舞的星，用彼此的交错编出光的节拍。

**食双星（Eclipsing Binary）** 是两颗互相绕转的恒星。当轨道面恰好侧对地球，它们会定期互相掩食，产生可预测的亮度起伏。这是一种干净到近乎优雅的周期信号——开普勒轨道力学在望远镜里直接可见的呈现。

这个项目做的事很简单：把我们之前在 [U(1) 太阳周期](https://github.com/eluckydog/u1-solar-modeling) 分析中用的方法（Hilbert 相位、Rayleigh 检验、von Mises 圆统计），搬到食双星上。

## 为什么值得做

**AGN QPO**（活动星系核的准周期振荡）是一个混沌系统——信号埋在红噪声里，周期时有时无，物理机制模糊。**食双星**是另一个极端：轨道周期精确到微秒，掩食形状由几何决定，物理模型几乎是完备的。

把同一套工具从极不确定搬到极确定，产生一个自然的对照实验：

| | AGN QPO | 食双星 |
|---|---|---|
| 信号 | 准周期，藏在红噪声里 | 确定性周期，信噪比极高 |
| 置信度 | Rayleigh Z 难超过 10 | **Rayleigh Z 可到 1000+** |
| 数据类型 | ZTF 稀疏采样 | **TESS 连续 27 天覆盖** |
| 物理模型 | 待定（共振? 喷流? 盘颤动?） | 开普勒轨道，一目了然 |
| 方法能做什么 | 判断"是否显著" | 判断"多显著 + 什么类型 + 是否稳定" |

## 第一轮结果

- **β Lyrae（渐台二）**完美验证：5 个 TESS sector，Rayleigh Z=371-1125，正确分类为 EB 型半分离双星
- **Algol（大陵五）**周期信号确认（Z~300），但亮星（V=2.1）超出 TESS 动态范围
- 另外 4 颗星的测试暴露了亮星饱和和 aperture 提取的问题

## 技术栈

- **数据**: MAST TessCut API → 30×30 TPF → 天光扣除测光
- **分析**: Lomb-Scargle + Rayleigh 双扫描 → 相位折叠 → von Mises 混合拟合 → O-C 时变检测
- **语言**: Python, NumPy, SciPy, AstroPy

## 改进方向

（第二轮）改用 TESS SPOC 高级数据产品避饱和 → 扩大目标到 V=11-13 → 模板匹配替代 von Mises 以正确分类 EA 型

---

*"When you have eliminated the impossible, whatever remains, however improbable, must be the truth." — 双星的轨道可能复杂，但光变曲线不会骗人。*
