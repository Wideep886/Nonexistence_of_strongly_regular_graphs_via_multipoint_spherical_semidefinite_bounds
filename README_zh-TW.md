# 以多點球面半正定界證明強正則圖不存在

廖振綺、俞韋亘 · [English](README.md)

定理 1 利用球面嵌入的基數上界排除四組強正則圖參數。下表列出現稿、可讀證書、驗證程式和完整參數表。

| 資料 | 檔案 |
| --- | --- |
| 修訂稿 | [PDF](paper/Nonexistence_of_strongly_regular_graphs_via_multipoint_spherical_semidefinite_bounds_v2.pdf) · [LaTeX](paper/Nonexistence_of_strongly_regular_graphs_via_multipoint_spherical_semidefinite_bounds_v2.tex) |
| 四組排除與五點證書範例 | [證書說明 PDF](certificates/certificate_guide.pdf) · [LaTeX](certificates/certificate_guide.tex) · [精確驗證程式](certificates/verify.py) · [有理數證書](certificates/data/) |
| 定理 1 的四份六點證書 | [完整矩陣與不等式餘量（PDF，214 頁）](certificates/Four_six_point_certificates_v2.pdf) · [獨立驗證程式](certificates/verify_independent.py) |
| 正文表 1 的十二組 Koolen–Gebremichel 候選 | [CSV](reproduction/table1.csv) · [程式輸入及界值](certificates/table1.json) |
| 附錄 B 使用的 Brouwer 完整表，至 1,300 個頂點 | [PDF](reproduction/brouwer_h2_h6.pdf) · [CSV](reproduction/brouwer_h2_h6.csv) · [表格範圍與欄位說明](reproduction/README.md) · [逐列證書與驗證](reproduction/brouwer_witnesses/) |
| 2026 年 9 月 29 日的 arXiv 首版 | [原稿 PDF](arxiv_v1/paper/2609.37901v1.pdf) · [首版程式與驗證說明](arxiv_v1/README_zh-TW.md) · [封存來源](arxiv_v1/ARCHIVE.md) |

## 為什麼改寫模型？

首版將有限的內積標籤放入 de Laat 等人的多點半正定規劃框架。修訂稿以有限組態的計數直接寫出矩陣。設 $N_P$ 為球面集合 $X$ 中帶標號組態 $P$ 的個數，取 $y_P=N_P/|X|$。固定參考組態 $H$ 與 Gegenbauer 次數 $k$ 後，矩陣條件便是

$$
\sum_P y_P C_{H,k}(P)\succeq0.
$$

在每個 $P$ 內枚舉 $H$ 的嵌入即可得到係數。這樣寫使正文的矩陣推導更精簡，也方便接著推導對偶與三點解析界。對以下四組參數，兩種實作只使用維度和兩個內積，即可驗出相同的六點整數上界。圖若存在，球面嵌入就有 $v$ 個點，所以上界小於 $v$ 即排除該圖。

| 強正則圖參數 $(v,\kappa,\lambda,\mu)$ | 球面嵌入 $(n,a,b)$ | 兩版的六點界 | 現稿的五點排除 |
| --- | --- | ---: | ---: |
| (351, 140, 73, 44) | (26, −11/70, 8/35) | 348 < 351 | |
| (550, 162, 75, 36) | (33, −1/9, 7/27) | 506 < 550 | 546 < 550 |
| (703, 182, 81, 35) | (37, −5/52, 7/26) | 592 < 703 | 662 < 703 |
| (1344, 221, 88, 26) | (56, −1/17, 5/17) | 1307 < 1344 | |

## 精確驗證

每份六點證書列出 114 個對偶矩陣和 208 條係數不等式的精確餘量。完整表格的第 1 頁列出各組參數的頁碼，第 2 頁說明索引並示範一條不等式的驗算。

請使用 Python 3.9 或更新版本，從專案根目錄執行下列指令。驗證已保存的證書只需 Python 標準函式庫。

```sh
python3 certificates/verify.py --all
python3 certificates/verify.py --order 550
python3 certificates/verify.py --order 550 --level 5 --rows --report 550_h5_report.json
```

第一行檢查四份六點證書及兩份五點證書。第二行單獨檢查 550 頂點的六點證書。第三行重現附錄 A.1 的五點範例，目標值為 $54699/100$，並以精確值輸出每一塊矩陣的秩及每條係數不等式的餘量。程式從圖參數推回球面嵌入，檢查所有區塊半正定，並逐一驗證所有可行組態的係數不等式。

若要用第二套公式獨立驗證四份六點證書，執行 `python3 certificates/verify_independent.py`。它直接展開 Gegenbauer 多項式重建係數，以順序主子式檢查正定性。這四份六點證書的區塊皆正定。五點範例含奇異區塊，可用上方的主驗證器核對。

核對正文表 1 全部十二組參數、每組二至六點共 60 格，可執行

```sh
python3 certificates/ly_nf.py --table certificates/table1.json --directory certificates/data
```

目錄中另有一份未壓縮的 550 頂點五點 JSON，對應 PDF 中可直接閱讀的有理數分解。Brouwer 完整表收錄附錄 B 快照中，標示為未決或不存在的 3,265 列參數（含補圖）。63 頁 PDF 與 CSV 都逐列列出二至六點的五欄界，正文節錄了六點界小於頂點數的 292 列。1,344 頂點一組請見正文表 1。

## 重新搜尋

數值搜尋使用 NumPy、SciPy 和 Clarabel 的 Python 介面，從表列整數界設定目標，搜尋對偶矩陣、有理化，最後做精確驗證。例如重新搜尋 550 頂點的六點證書：

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r certificates/requirements-search.txt
.venv/bin/python certificates/search_direct.py certificates/table1.json new_search --v 550 --levels 6
python3 certificates/ly_nf.py new_search/550_h6.json.gz --target 506
```

## 授權

專案程式沿用 [MIT 授權](LICENSE)。arXiv 首版文章依其公開的 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) 授權保存。首版所附求解器的[第三方授權與聲明](arxiv_v1/extras/third_party/README.md)也隨原始碼保留。
