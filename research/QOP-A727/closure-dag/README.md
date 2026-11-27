# QOP-A727（`op_a72722e455d85d55`）結案 DAG：雙錯誤置換不變量子位元碼的最小碼長

**CLOSED（已完全解決：`n_min^PI(2) = 19`）｜ 2026-11-28**

## 原題

求二維置換不變（permutation-invariant, PI）量子位元碼 $\mathcal{Q} \subseteq \operatorname{Sym}^n(\mathbb{C}^2)$ 在距離 $d(\mathcal{Q}) \ge 5$（可修正任意 2-qubit 錯誤，$t = 2$，不假設實係數或任何 Pollatsek–Ruskai ansatz，同時涵蓋奇偶碼長）下的最小物理量子位元數 $n_{\min}^{\mathrm{PI}}(2)$：是否等於 $19$？

- 來源：[QIQCOP Zoo (`op_a72722e455d85d55`)](https://github.com/davidlueng986-alt/quantum-open-problems/blob/main/database/problems_json/op_a72722e455d85d55.json)
- 結案答案：**Yes，$n_{\min}^{\mathrm{PI}}(2) = 19$。**

## 結案證明結構

```mermaid
flowchart TD
    R["原題結案: n_min^PI(2) = 19 (CLOSED)"] --> UPPER["n = 19 存在性: 複數 ((19,2,5)) PI 碼與 AAB24 上界 (PROVED)"]
    R --> LOWER["全體 n <= 18 不可能性 (PROVED)"]
    LOWER --> TRIV["1 <= n <= 4: 初等跡和矛盾 K=1 != 2 (PROVED)"]
    LOWER --> LP17["5 <= n <= 17: 內稟 SU(2) MacWilliams LP 13份精確有理數 Farkas 憑證 (PROVED)"]
    LOWER --> SDP18["n = 18: 3-copy SU(2) 等變 SDP (Lambda^3=0 + 拷貝3部分轉置) 嚴格內點對偶憑證 (PROVED)"]
    UPPER --> W19["verify_n19_code.py: 24個 a=1..4 球張量算符 KL 誤差 <= 1e-12"]
    SDP18 --> V18["verify_n18_sdp.py: 224塊 Cholesky PD + 163,734.8倍餘裕反證"]
```

## 各區間驗證憑證與工具

| 區間 | 性質 | 狀態 | 獨立驗證程式與憑證 |
| --- | --- | --- | --- |
| $1 \le n \le 4$ | 初等跡和矛盾 | `PROVED` | 對 $n \le d-1=4$，全部權重滿足 $B_b = A_b$，故 $\frac{1}{K} = \sum A_b = \sum B_b = K \implies K=1 \neq 2$。 |
| $5 \le n \le 17$ | 精確有理數 Farkas 憑證 | `PROVED` | [`verify_farkas.py`](../verify_farkas.py) 以純標準庫 `fractions.Fraction` 驗證 [`farkas_t2_n5_to_17.json`](../farkas_t2_n5_to_17.json) 全數 13 份有理數不可行憑證。 |
| $n = 18$ | 3-copy $\mathrm{SU}(2)$ 等變 SDP 嚴格對偶憑證 | `PROVED` | [`verify_n18_sdp.py`](../verify_n18_sdp.py) 載入 [`n18_dual_cert.json.gz`](../n18_dual_cert.json.gz)，於純 CPU 下用 Wigner 6-j 與 canonical 基底重建全體算子，驗證 $z_{\text{in}} \ge 9.188\times 10^{-13}$、全部 224 個 PSD 對偶矩陣塊 Cholesky 嚴格正定（$\lambda_{\min} = 10^{-11}$）、對偶間隙 $\text{rhs} = -6.799148\times 10^{-5} < 0$，且物理碼張量先驗範數上界 $\|x\|_2 < 9$ 下最大殘差僅 $4.153\times 10^{-10}$（安全餘裕 **163,734.8 倍**）。另以 `((7,2,3))` 碼（`min_t = 6.33e-11`）與複數 `((19,2,5))` 碼（`min_t = 3.03e-12`）雙向校正零誤差。 |
| $n = 19$ | 顯式 `((19, 2, 5))` PI 碼存在性 | `PROVED` | Aydin–Alekseyev–Barg (2024) 構造，以及 [`verify_n19_code.py`](../verify_n19_code.py) 對 [`n19_witness.json`](../n19_witness.json) 全數 $a=1..4$ 共 24 個 $\mathrm{SU}(2)$ 球張量 KL 條件之高精度驗證。 |
