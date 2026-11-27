# Q-04-AME84（`op_b08ad9d4371ed0cb` / OQP #35）結案 DAG：八個四能級系統絕對最大糾纏態 `AME(8, 4)`

**OPEN（已校正 16-qubit 分裂對 MacWilliams 與影子線性規劃；單拷貝 LP 尚無法排除非穩定子 `AME(8, 4)`）｜ 2026-11-28**

## 原題

是否存在八個四能級子系統（$q = 4$）的絕對最大糾纏態 $\operatorname{AME}(8, 4)$，使得所有 $4|4$ 兩體約化密度矩陣均為完全混合態 $\frac{I_{256}}{256}$？等價於是否存在量子 MDS 碼 $((7, 4, 4))_4$ 或 $\llbracket 8, 0, 5 \rrbracket_4$。

- 來源：[`frontier-science-open-problems` (`Q-04`)](https://github.com/davidlueng986-alt/frontier-science-open-problems/blob/main/registry/problems.jsonl) / [QIQCOP Zoo (`op_b08ad9d4371ed0cb`)](https://github.com/davidlueng986-alt/quantum-open-problems/blob/main/database/problems_json/op_b08ad9d4371ed0cb.json) / [Formal Conjectures OQP #35](https://github.com/davidlueng986-alt/formal-conjectures/blob/main/FormalConjectures/OpenQuantumProblems/35.lean)
- 已知狀況：Shi–Zhang–Zhao–Li (2026) 已證明不存在**穩定子型（stabilizer）** `AME(8, 4)`，但**一般非穩定子**態的存在性仍未決；相反地，$n=4, 6$（如 `AME(6, 4)`）已知存在。

## 結案邏輯與方法學陷阱校正

將 $(\mathbb{C}^4)^{\otimes n}$ 視為 $n$ 對共 $2n$ 個量子位元，每對的 $16$ 個 Pauli 算符按二進位權重分裂為 $w=0$（$1$ 個）、$w=1$（$6$ 個）與 $w=2$（$9$ 個）。記對計數向量為 $(u, v)$（滿足 $u+v \le n$，其四能級權重為 $u+v$），則精確 $2n$-qubit MacWilliams 變換矩陣 $M$ 滿足有理數對合 $M^2 = I$。

```mermaid
flowchart TD
    R["原題結案: 是否存在一般 AME(8,4) ?"] --> LP["2n-qubit 分裂對 MacWilliams + 單量子位元影子 (-1)^u LP"]
    LP --> CALIB["已知存在態校正: AME(4,4), AME(6,4) -> Feasible (PASS)"]
    LP --> CHECK8["AME(8,4) -> Feasible (單拷貝無法排除)"]
    CALIB --> WARN["排雷: 偽四能級符號 (-1)^{u+v} 誤殺 AME(6,4) -> 嚴禁使用"]
    CHECK8 --> NEXT["下一步: 多拷貝 / 四能級 Terwilliger SDP 障礙或連續梯度搜尋"]
```

## 本專案已確立成果

| 項目 | 性質 | 狀態 | 證據與驗證範圍 |
| --- | --- | --- | --- |
| 16-qubit 分裂對精確 MacWilliams 矩陣 $M$ | 精確有理數對合驗證 | `PROVED` | [`verify_ame84_lp.py`](../verify_ame84_lp.py) 以 `fractions.Fraction` 驗證 $n=4, 6, 8$ 下 $M^2 = I$ 精確成立。 |
| 已知存在態校正 (`AME(4,4)`, `AME(6,4)`) | 正反對照校正 | `PROVED` | 正確 $2n$-qubit 影子（符號 $(-1)^u = (-1)^{u+2v}$）通過 `AME(4,4)` 與 `AME(6,4)`；誤用粗粒四能級符號 $(-1)^{u+v}$ 會錯誤判定 `AME(4,4)` 與 `AME(6,4)` 不可行。 |
| `AME(8,4)` 16-qubit 影子 LP 檢驗 | 單拷貝存在性界線確定 | `PROVED` | 在正確 $2n$-qubit MacWilliams 與影子約束下，`AME(8,4)` 仍保持可行，確立僅靠 16-qubit 單拷貝量子權重枚舉子不足以解決 `AME(8,4)`。 |
