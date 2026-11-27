# QOP-2FBA（`op_2fba72464e1b4de4`）結案 DAG：置換不變量子位元碼的最小碼長通式

**OPEN（已為 $t=1..5$ 產出 147 份精確有理數不可行憑證）｜ 2026-11-28**

## 原題

對所有整數 $t \ge 1$，求二維置換不變（permutation-invariant, PI）量子位元碼 $\mathcal{C} \subseteq \operatorname{Sym}^n(\mathbb{C}^2)$ 具備距離 $d(\mathcal{C}) \ge 2t + 1$ 之最小物理量子位元數 $n_{\min}^{\mathrm{PI}}(t)$：是否恆等於 $3t^2 + 3t + 1$？（Bond 等人 Conjecture 3.1，`arXiv:2603.10981`。）

- 來源：[QIQCOP Zoo (`op_2fba72464e1b4de4`)](https://github.com/davidlueng986-alt/quantum-open-problems/blob/main/database/problems_json/op_2fba72464e1b4de4.json)
- 已知狀況：$t=1$ 已有 $n_{\min}^{\mathrm{PI}}(1)=7$（Pollatsek–Ruskai + Kubischta–Teixeira `arXiv:2604.16023`）；$t \ge 2$ 尚未於任意複數子空間下獲得下界認證。

## 本專案已確立下界（無 ansatz 限制）

透過精確有理數（`fractions.Fraction`）實作 Kubischta–Teixeira 內稟 $\mathrm{SU}(2)$ MacWilliams 矩陣與 Farkas 對偶憑證（[`farkas_t1_to_t5.json`](../farkas_t1_to_t5.json) 與 [`verify_all_farkas.py`](../verify_all_farkas.py)），獲得對全體複係數與奇偶長度皆嚴格成立之下界：

| $t$ | 距離 $d = 2t+1$ | 精確 Farkas 排除區間 | 所得下界 / 狀態 | 已知上界 / 猜想值 $3t^2+3t+1$ |
| --- | --- | --- | --- | --- |
| 1 | 3 | $3 \le n \le 6$（$n \le 2$ 平凡排除） | **7（已閉合）** | 7 |
| 2 | 5 | $5 \le n \le 17$（LP）+ **$n = 18$（3-copy SDP，[QOP-A727](../../QOP-A727/closure-dag/README.md)）** | **19（已閉合）** | 19 |
| 3 | 7 | $7 \le n \le 31$（$n \le 6$ 平凡排除） | **$n_{\min}^{\mathrm{PI}}(3) \ge 32$** | 37（`BMO+26` 數值上界／猜想） |
| 4 | 9 | $9 \le n \le 50$（$n \le 8$ 平凡排除） | **$n_{\min}^{\mathrm{PI}}(4) \ge 51$** | 61（`BMO+26` PR 家族數值線索） |
| 5 | 11 | $11 \le n \le 73$（$n \le 10$ 平凡排除） | **$n_{\min}^{\mathrm{PI}}(5) \ge 74$** | 91（`BMO+26` PR 家族數值線索） |

## 關鍵觀察

單拷貝（1-copy）內稟 $\mathrm{SU}(2)$ MacWilliams LP 給出之下界呈漸近 $\approx 2.3 t^2$（$7, 18, 32, 51, 74$），自 $t=2$ 起嚴格低於 $3t^2+3t+1$（缺口分別為 $1, 5, 10, 17$）。本專案已於 [QOP-A727](../../QOP-A727/closure-dag/README.md) 證明 3-copy $\mathrm{SU}(2)$ 等變 SDP（加入 $\Lambda^3=0$ 與部分轉置 $\widetilde{T}_3$）足以精確彌合 $t=2$ 的最後缺口（$n=18$），進而徹底閉合 $n_{\min}^{\mathrm{PI}}(2) = 19$；後續突破口在於將該 3-copy 等變 SDP 擴展至 $t=3$（$32 \le n \le 36$）。
