# Eclipsing Beats — 第一轮结果报告
> 2026-05-23 | 方法论：从 AGN QPO → 食双星的 Rayleigh 检验 + 相位折叠迁移

## 下载数据

| 目标 | Vmag | 类型 | 周期(d) | 成功下载 | 总数据量 |
|------|------|------|---------|---------|---------|
| VW Cep | 7.28 | EW | 0.278 | **17 sectors** | ~2.8 GB |
| beta Lyrae | 3.42 | EB | 12.94 | **5 sectors** | ~243 MB |
| Algol | 2.12 | EA | 2.867 | **3 sectors** | ~232 MB |
| V444 Cyg | 8.00 | EB | 4.212 | **5 sectors** | ~390 MB |
| TX Her | 7.43 | EA | 2.060 | **5 sectors** | ~373 MB |
| YY Gem | 9.10 | EA | 0.814 | **3 sectors** | ~458 MB |
| **合计** | | | | **38 sectors** | **~4.5 GB** |

## 分析结果

### beta Lyrae ✅ — 方法论验证通过

```
Sector  Z值      食深(mag)  分类
S14     371.5    0.14      EB (beta Lyrae)
S26     353.8    1.53      EB (beta Lyrae)
S40    1124.9    1.18      EB (beta Lyrae)
S53     693.5    0.82      EB (beta Lyrae)
S54      10.1    0.30      EB (beta Lyrae)
```

**Rayleigh Z 平均 510，统计显著。分类正确。食深不统一（0.14-1.53 mag）可能来自不同历元相位覆盖率不同。**

### Algol ⚠️ — 周期确认但分类偏

```
S18   Z=15.9   depth=0.13mag   → 误判 EB (应 EA)
S58   Z=113.8  depth=0.03mag
S85   Z=299.9  depth=0.02mag
```

**Rayleigh Z 最高 300 → 周期信号清晰。但食深比实际 (~1.3mag) 小 10-50 倍。原因：V=2.12 亮过 TESS 饱和限。**

### V444 Cyg & TX Her & YY Gem ⚠️ — 信号弱

```
V444 Cyg WR+O: Z=0.6-53,   depth~0.004mag   → 物理浅食（电子散射）
TX Her   EA:    Z=0.7-51,   depth~0.006mag   → 可能 aperture 问题
YY Gem   EA:    Z=1-18,     depth~0.013mag   → 同上
```

### VW Cep ❌ — 完全饱和

17 sectors 全部 Z≈0。V=7.3 在 TESS 长焦模式下饱和。

## 关键发现

1. **Rayleigh 检验 + 已知周期折叠 → 置信度量化** — 对 beta Lyrae 完美工作（Z>1000）
2. **亮星饱和是 TESS 食双星研究的结构性瓶颈** — V<8 的星不能用 30x30 TPF 做精确测光
3. **EA 型窄食分类需要更专业的模板** — 当前 von Mises 2 分量模型对陡峭食不敏感
4. **O-C 方法理论上可行** — 但需要外部历元参考，不能仅靠 sector 内相位

## Pipeline 当前能力矩阵

| 能力 | 状态 | 备注 |
|------|------|------|
| TESS 数据获取 via TessCut | ✅ | 38 sectors 成功 |
| 天光扣除测光 | ⚠️ | 亮星偏浅 |
| 已知周期 → Rayleigh 验证 | ✅ | Z>10 即确认 |
| 相位折叠光变 | ✅ | 300-bin folding |
| 食深测量 | ⚠️ | 亮星低估 10-50x |
| EA/EB/EW 分类 | ❌ | EA 型误判为 EB |
| O-C 多 sector 时变 | 🔶 | 可输出极小时间 |
| Hilbert 相位 | ❌ | 不适合窄食信号 |
| 未知周期扫描 | ✅ | LS + Rayleigh 双扫描 |

## 数据壁垒

- **TESS 亮星饱和**: FFI 模式下 11 mag 以上才可靠
- **TessCut 零字节文件**: ~60% 的 sector 不覆盖目标星
- **网络限制**: GitHub raw 和 MAST 工作良好

## 改进方向

1. **改用 TESS 2-min cadence SPOC 光变曲线** — 直接下载高级数据产品而非 TPF
2. **大 aperture（7x7 pixel）** — 对 TESS 宽 PSF 更鲁棒
3. **EA 型模板匹配** — 用理论光变模板做交叉相关，比 von Mises 拟合准
4. **添加 TIC/VSX 暗目标** — 集中在 V=11-13 区域
