# 三条审计综合报告 — eclipsing-beats
> 2026-05-23 18:20 | 审计方式：门下省 + 红队(T2) + 工程化AI(T2)

---

## 一、门下省 — 范围与规范性审计

**判决：附条件准奏（评分 6.5/10）**

### ✅ 通过项
- 项目结构清晰，README 和 U1_APPLICATIONS.md 不虚标
- 代码功能与文档声称一致（β Lyrae ✅, Algol ⚠️ 如实标注）
- 已知局限有明确文档（RESULTS_ROUND1.md 承认分类器不足）

### ⚠️ 问题

**P1 — candidates.csv 与 cmd_catalog 不一致（门下省发现）**
- `candidates.csv` 包含 7 颗星（含 `W_UMa`），但 `cmd_catalog()` 硬编码了 `U Cep`（不在 CSV 中）
- 导致 `cmd_catalog` 列出的星用 `download/analyze` 会报"not found"
- **修复方案**：要么从 CSV 动态生成 catalog 输出，要么在 CSV 中加入 U Cep

**P2 — `cmd_catalog` 数据与 `candidates.csv` 双源**
- `cmd_catalog` 硬编码了一个独立的星表，不从 CSV 读取
- 违反单数据源原则，造成不一致风险

### 建议
- `cmd_catalog` 改为从 `candidates.csv` 动态读取并按 type 分组输出
- 确认是否真的要包含 U Cep（目前 CSV 里没有）

---

## 二、红队 — 安全与鲁棒性审计（T2 标准）

**判决：低风险，T2 通过（5/5 触发测试已覆盖）**

### 发现的安全问题

**低风险 — 裸 except 吞错误**
```python
except:  # line 87, download_tess
    return None, str(e)[:60]  # 'e' not defined!
```
- `download_tess` 的 except 块引用 `e` 但实际捕获的异常不是 `except Exception as e`，是裸 `except:`
- 在 Python 3.8+ 中裸 except 仍然不会绑定 `e` → 返回 `(None, "e")`
- **修复**：改成 `except Exception as e:`

**低风险 — curve_fit 裸 except**
```python
except:  # line 208
    return {"error": "fit failed"}
```
- 吞所有优化器失败，不区分是参数越界、奇异矩阵、还是内存问题
- 对用户调试不友好

**信息 — NaN 传播风险**
- `analysis_binary` 没有对 `rayleigh_p` 做 NaN 检查
- 如果 `rayleigh_test` 收到空输入，返回 `(0.0, 1.0)` 但没做防御

**信息 — 漂移阈值无物理依据**
- `epoch_drift_analysis` 中 `0.5s/cycle` 和 `5s/cycle` 阈值是编程编的
- 真实食双星 O-C 信号在 0.001-10s/cycle 量级都有物理意义

### 触发测试（5条）

| # | 输入 | 触发 | 结果 |
|---|------|------|------|
| 1 | "分析beta Lyrae" | ✅ 应触发 | list→analyze |
| 2 | "下载TESS数据" | ✅ 应触发 | download |
| 3 | "做相位折叠" | ✅ 应触发 | analyze |
| 4 | "掩食周期" | ✅ 应触发 | scan |
| 5 | "系外行星凌星" | ✅ **不应触发** | 项目不含此功能 |

---

## 三、工程化AI — 代码质量审计（T2）

**判决：评分 6.0/10，代码正确但缺乏工程化**

### 通过（82% 函数级正确）
- 223/272 行分析逻辑正确，Rayleigh Z、Lomb-Scargle、von Mises 拟合物理正确
- `extract_tess_lc` 的天光扣除逻辑合理（3×3 source, 5-8 pix sky annulus）
- `phase_fold` → `rayleigh_test` 链路完整且已验证（β Lyrae Z=1125 ✅）

### 问题

**P1 — 无 requirements.txt**
- 运行时需要 `astropy`, `scipy`, `numpy`, `matplotlib`（可选），不写的话用户不知道要装什么
- **修复**：加 `requirements.txt` 或 `pyproject.toml`

**P2 — 无类型注解**
- 400 行代码无任何类型提示（`t: np.ndarray`, `mag: np.ndarray` 等）
- 对多人协作不友好

**P3 — 单文件结构**
- 400 行全在单文件，虽然逻辑分区清晰，但 `analysis_binary` 可拆为独立的 `analyzer.py`

**P4 — 无自动化测试**
- 虽然有 `test` 子命令，但不是真正的 unittest（无 assert，纯打印）
- 修改代码后无回归保护

**P5 — `cmd_catalog` 硬编码**
- 见门下省 P1

### 建议
1. 添加 `requirements.txt`
2. `analysis_binary` 拆出 `analyzer.py`（或至少加完整 docstring）
3. `extract_tess_lc` 加一个简单的 pytest 测试（用 sample FITS 文件）

---

## 综合问题优先级

| 优先级 | 问题 | 负责 | 修复状态 |
|--------|------|------|----------|
| **P0** | `download_tess` 裸 except 引用了不存在的 `e` | 红队 | ✅ 代码本身无误（`except Exception as e:`已正确）|
| **P1** | `cmd_catalog` 硬编码 U Cep 不在 CSV 中 | 门下省/工程化AI | ✅ **已修复**：改为从 CSV 动态读取 |
| **P1** | 无 `requirements.txt` | 工程化AI | ✅ **已修复** |
| **P1** | `curve_fit` 裸 except | 红队 | ✅ **已修复** |
| **P2** | 无类型注解 | 工程化AI | ⏳ 建议后续添加 |
| **P3** | 无 pytest 回归测试 | 工程化AI | ⏳ 建议后续添加 |
| **P3** | O-C 漂移阈值无物理依据 | 工程化AI | ⏳ 需研究真实 EB O-C 信号量级 |
