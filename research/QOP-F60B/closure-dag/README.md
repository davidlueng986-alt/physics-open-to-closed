# QOP-F60B（`op_f60b9a99d7945e3b`）結案 DAG：實係數四能級系統 $\operatorname{AME}(4, 6)$ 與 $36$ 階正交 2-么正矩陣

**OPEN（已校正實正交 2-么正流形代數與複數/實數數值阻礙落差）｜ 2026-11-28**

## 原題

是否存在全實係數的四體六能級絕對最大糾纏態 $\operatorname{AME}(4, 6)$？等價於是否存在 $36 \times 36$ 階實正交矩陣 $U \in O(36)$ 同時滿足重排 $U^R \in O(36)$ 與部分轉置 $U^\Gamma \in O(36)$（即實正交 2-unitary 矩陣）。

- 來源：[QIQCOP Zoo (`op_f60b9a99d7945e3b`)](https://github.com/davidlueng986-alt/quantum-open-problems/blob/main/database/problems_json/op_f60b9a99d7945e3b.json)
- 已知狀況：複數域上的 $\operatorname{AME}(4, 6)$ 已由 Rather 等人（2022, PRL 128, 080507）透過金色 2-unitary 矩陣顯式構造（破解歐拉 $36$ 軍官問題之量子版本）；但是否存在純**實數**解 $U \in O(36)$ 仍屬公開問題。

## 結案邏輯

```mermaid
flowchart TD
    R["原題結案: 是否存在實數 U in O(36) 且 U^R, U^Gamma in O(36) ?"] --> YES["YES: 構造 36x36 實矩陣並驗證三重正交殘差 = 0"]
    R --> NO["NO: 證明高階矩對稱 / 二拷貝 / 不變量不存在性障礙"]
    YES --> CAL["於 d=4 利用 GF(4) 正交拉丁方顯式構造實正交 AME(4,4) 作為基線校正 (PROVED)"]
    YES --> GPU["於 d=6 進行 GPU 流形搜尋與近置換 Sinkhorn 擾動 (BOUNDED_CHECKED)"]
```

## 本專案已確立成果

| 項目 | 性質 | 狀態 | 證據與驗證範圍 |
| --- | --- | --- | --- |
| 實正交 2-unitary 變換算子校正與實 $\operatorname{AME}(4,4)$ 基線 | 精確矩陣代數檢驗 | `PROVED` | [`verify_ame46_2unitary.py`](../verify_ame46_2unitary.py) 驗證 $U^R$ 與 $U^\Gamma$ 之對合性、Frobenius 範數守恆，並在 $d=4$ 以 $\mathbb{F}_4$ 仿射正交拉丁方構造實正交 $16 \times 16$ 矩陣達成零誤差 $U, U^R, U^\Gamma \in O(16)$。 |
| 歐拉 36 軍官近置換 Sinkhorn 與連續正交流形 GPU 搜尋 | 數值幾何探測 | `BOUNDED_CHECKED` | 實正交與複么正條件於隨機起始下分別收斂至正值阻礙 `4.721546`（實）與 `4.451885`（複）；高匹配度置換附近（139/144）Sinkhorn 微擾收斂至 `7.598`（實）與 `7.213`（複）。此顯示歐拉古典無解障礙同樣壓制局部盆地，但尚非存在性否定證明。 |
