# QOP-4765（`op_4765bc6f2ac91d46`）結案 DAG：七量子位元距離為三的三維量子碼 $((7,3,3))_2$ 存在性

**OPEN（已驗證 Steane 碼構造、精確有理數 LP 界限 $K_{\max} \le 10/3$，及完成全部 13 個 $\mathbb{Z}_7$ 不變扇區 GPU 搜尋）｜ 2026-11-28**

## 原題

是否存在參數為 $((7, 3, 3))_2$ 的七量子位元量子糾錯碼（即 $(\mathbb{C}^2)^{\otimes 7}$ 中距離至少為 $3$ 的三維子空間 $P = P^\dagger = P^2, \operatorname{Tr} P = 3$，可修正任意單量子位元錯誤，不假設穩定子或 CWS 結構）？換言之，是否 $K_{\max}(7, 3) \ge 3$？

- 來源：[QIQCOP Zoo (`op_4765bc6f2ac91d46`)](https://github.com/davidlueng986-alt/quantum-open-problems/blob/main/database/problems_json/op_4765bc6f2ac91d46.json)
- 已知範圍：$K_{\max}(7, 3) \in \{2, 3\}$，已知構造為 Steane 穩定子碼 $\llbracket 7, 1, 3 \rrbracket$（$K = 2$）。

## 結案邏輯

```mermaid
flowchart TD
    R["原題結案: K_max(7, 3) >= 3 ?"] --> YES["YES: 存在 ((7,3,3))_2 碼"]
    R --> NO["NO: K_max(7, 3) = 2"]
    NO --> LB["下界 K>=2: Steane ((7,2,3))_2 210條 KL 條件精確驗證 (PROVED)"]
    NO --> LP1["1-copy MacWilliams + 影子 LP 上界 <= 10/3 -> 排除 K>=4 (PROVED)，但 K=3 仍可行"]
    NO --> Z7["全部 13 個循環對稱 Z_7 等變扇區與 256 組無約束 GPU 搜尋皆阻滯於正殘差 (BOUNDED_CHECKED)"]
    NO --> SDP["下一步: 一般性 7-qubit Hamming 方案 Terwilliger SDP 排除 K=3 (OPEN_OBLIGATION)"]
    YES --> CONS["構造無對稱或非 CWS 反例並驗證 210 條 KL 條件 (OPEN_OBLIGATION)"]
```

## 本專案已確立成果

| 項目 | 性質 | 狀態 | 證據與驗證範圍 |
| --- | --- | --- | --- |
| Steane $\llbracket 7, 1, 3 \rrbracket$ 顯式構造驗證 | 精確量子碼驗證 | `PROVED` | [`verify_7qubit_lp.py`](../verify_7qubit_lp.py) 構造 $((7,2,3))_2$ 並驗證全數 210 條權重 1–2 Pauli Knill–Laflamme 條件誤差 $< 10^{-13}$。 |
| 精確二元量子 MacWilliams + Rains 影子 LP | 精確有理數 Farkas 驗證 | `PROVED` | 確立 1-copy LP 精確臨界值為 $K_{\max}^{\mathrm{LP}}(7, 3) = \frac{10}{3}$；提供 $K=4$ 之精確有理數 Farkas 排除憑證，並驗證 $K=3$ 在單拷貝層級仍可滿足線性規劃。 |
| 無約束及全體 $\mathbb{Z}_7$ 扇區 GPU 搜尋 | 大規模流形優化探測 | `BOUNDED_CHECKED` | 256 組無約束隨機起點最佳殘差停滯於 $1.1027274$；將 $(\mathbb{C}^2)^{\otimes 7}$ 精確正交分解為循環移位 $\mathbb{Z}_7$ 之特徵子空間後，於全部 13 個不等價特徵值三元組 $(k_1, k_2, k_3)$ 執行 GPU 搜尋，全數收斂至正值阻礙（最佳扇區 `(0,1,6)` 為 `1.097817`，其餘 12 扇區皆 $\ge 1.805$），強烈暗示任何可能解必不具 $\mathbb{Z}_7$ 循環對稱（此數值下界非不可能定理）。 |
