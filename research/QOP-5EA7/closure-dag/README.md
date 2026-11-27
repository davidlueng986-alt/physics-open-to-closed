# QOP-5EA7（`op_5ea7cb9abb281829`）結案 DAG：七量子位元距離為二的量子碼最佳維度 $K_{\max}^{(2)}(7, 2)$

**OPEN（已顯式構造並驗證非加性 $((7, 24, 2))_2$ CWS 碼，並以精確有理數 Rains 影子恆等式證明 $K \le 80/3 \implies K \le 26$）｜ 2026-11-28**

## 原題

求七量子位元 $(\mathbb{C}^2)^{\otimes 7}$ 上可偵測所有單量子位元錯誤（距離 $d \ge 2$）的量子碼之最大維度 $K_{\max}^{(2)}(7, 2)$：其精確值為 $24$、$25$ 還是 $26$？（不假設穩定子、純度或 CWS 結構。）

- 來源：[QIQCOP Zoo (`op_5ea7cb9abb281829`)](https://github.com/davidlueng986-alt/quantum-open-problems/blob/main/database/problems_json/op_5ea7cb9abb281829.json)

## 結案邏輯

```mermaid
flowchart TD
    R["原題結案: K_max^(2)(7, 2) in {24, 25, 26}"] --> LB24["下界 >= 24: 顯式 ((7,24,2))_2 非加性 CWS 圖碼 (PROVED)"]
    R --> UB26["上界 <= 26: 精確有理數 Farkas 影子恆等式 K <= 80/3 (PROVED)"]
    R --> GAP["待決區間: 是否存在非 CWS 的 ((7,25,2))_2 或 ((7,26,2))_2 ?"]
    GAP --> GPU25["128 組無約束 GPU 搜尋 K=25 殘差 >= 12.58 (BOUNDED_CHECKED)"]
    GAP --> NEXT["下一步: 多拷貝 Hamming Terwilliger SDP 檢查 K=25/26 是否不可行 (OPEN_OBLIGATION)"]
```

## 本專案已確立成果

| 項目 | 性質 | 狀態 | 證據與驗證範圍 |
| --- | --- | --- | --- |
| 顯式非加性 $((7, 24, 2))_2$ CWS 圖碼構造 | 精確向量空間與 KL 驗證 | `PROVED` | [`verify_7qubit_d2.py`](../verify_7qubit_d2.py) 實作 7 頂點圖態與 24 個二進位碼字，驗證 24 條基底正交誤差 $1.11\times 10^{-16}$、全數 21 條權重 1 Pauli Knill–Laflamme 條件 $| \langle i | E | j \rangle | \le 5.07\times 10^{-17}$。 |
| 精確有理數 Farkas / Rains 影子證明 $K \le 26$ | Closed-form 代數有理數證明 | `PROVED` | 建立 $5(B_0 - A_0) + (B_1 - A_1) - 2 S_0 = (\frac{3K}{16} - 5)A_0 + (\frac{3K}{16}-1)A_1 + \frac{K}{128}(16 A_2 + 16 A_3 + 8 A_4 + 8 A_5)$，對所有整數 $K \ge 27$ 產生嚴格矛盾（精確臨界 $K_{\max}^{\mathrm{LP}} = 80/3$）。 |
| $K=25$ GPU 流形搜尋 | 多重隨機起點數值探測 | `BOUNDED_CHECKED` | 128 組無約束起點於 $((7,25,2))_2$ 停滯於正值 `12.584721`（非存在性否定證明）。 |
