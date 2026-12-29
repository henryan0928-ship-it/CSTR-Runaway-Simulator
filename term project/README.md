# 非等溫連續攪拌槽反應器（CSTR）動態模擬與熱失控預警系統
*(Non-Isothermal CSTR Dynamic Simulator and Thermal Runaway Early Warning System)*

## 1. 程式功能與目的
在化學工業製程中，放熱反應（如聚合、氧化反應）的速率會隨溫度呈指數成長（Arrhenius 定律）。若冷卻系統散熱不及，將產生溫度與反應速率正回饋的「熱失控（Thermal Runaway）」工安事故。

本專題旨在透過 Python 建構一個互動式模擬與預警工具，解決以下問題：
* **安全操作邊界評估**：預測不同進料條件、冷卻水溫度與熱傳能力下的動態溫度變化，找出安全操作區間。
* **非線性系統與多重穩態視覺化**：將高度耦合的非線性常微分方程（ODEs）轉化為即時圖表，直觀呈現系統如何因微小擾動而從低溫穩態跳躍至高溫失控狀態。

**主要功能**：
1. 動態模擬反應器溫度 $T(t)$、濃度 $C_A(t)$ 與轉化率 $X_A(t)$ 隨時間的變化。
2. 自動繪製發熱曲線 $Q_g(T)$ 與移熱曲線 $Q_r(T)$，並精準標示所有穩態操作點（含多重穩態）。
3. 繪製相平面軌跡圖（Phase Plane）與向量場，展示系統收斂或發散的動態路徑。
4. 內建熱失控預警燈號，即時計算最高溫度 $T_{max}$、最大升溫速率 $(dT/dt)_{max}$ 與簡化版最大速率時間（TMR），並支援模擬數據匯出為 CSV。

---

## 2. 主要原理與理論依據
假設反應器內進行一級不可逆放熱反應 $A \rightarrow B$，槽內完全混合、體積 $V$ 固定，且密度 $\rho$ 與比熱 $C_p$ 為常數。

### 2.1 反應速率常數（Arrhenius 定律）
$$k(T) = k_0 \exp\left(-\frac{E_a}{RT}\right)$$

### 2.2 質量守恆方程式（Mole Balance）
$$\frac{dC_A}{dt} = \frac{1}{\tau}(C_{A0} - C_A) - k(T)C_A$$

### 2.3 能量守恆方程式（Energy Balance）
$$\frac{dT}{dt} = \frac{1}{\tau}(T_0 - T) + \frac{(-\Delta H_r)}{\rho C_p} k(T) C_A - \frac{UA}{\rho V C_p}(T - T_c)$$

### 2.4 穩態發熱與移熱曲線（多重穩態分析）
令 $\frac{dC_A}{dt} = 0$ 可得穩態濃度 $C_{A,ss} = \frac{C_{A0}}{1 + \tau k(T)}$，代入能量守恆可得：
* **發熱速率曲線**：$Q_g(T) = (-\Delta H_r) V k(T) \frac{C_{A0}}{1 + \tau k(T)}$（S 型曲線）
* **移熱速率曲線**：$Q_r(T) = \rho q C_p (T - T_0) + UA (T - T_c)$（直線）

當 $Q_g(T) = Q_r(T)$ 時即為系統穩態操作點。若出現三個交點，中間交點為**不穩定穩態點**，系統受到微擾將跳躍至低溫熄火點或高溫失控點。

### 2.5 變數定義表
| 符號 | 物理意義 | 單位 |
| :--- | :--- | :--- |
| $C_A, C_{A0}$ | 槽內濃度、進料濃度 | $\text{mol/L}$ |
| $T, T_0, T_c$ | 反應器溫度、進料溫度、冷卻夾套溫度 | $\text{K}$ |
| $V, q, \tau$ | 反應器體積、體積流率、滯留時間 ($\tau = V/q$) | $\text{L}, \text{L/min}, \text{min}$ |
| $k_0, E_a, R$ | 指前因子、活化能、氣體常數 | $\text{min}^{-1}, \text{J/mol}, \text{J/(mol}\cdot\text{K)}$ |
| $\Delta H_r$ | 反應熱（放熱反應 $\Delta H_r < 0$） | $\text{J/mol}$ |
| $\rho, C_p$ | 流體密度、比熱 | $\text{g/L}, \text{J/(g}\cdot\text{K)}$ |
| $UA$ | 總熱傳係數與熱傳面積乘積 | $\text{J/(min}\cdot\text{K)}$ |

### 2.6 數值方法：剛性常微分方程（Stiff ODEs）
由於 $k(T)$ 呈指數成長，熱失控瞬間溫度變化極為劇烈，屬於剛性問題（Stiff Problem）。本程式採用 `SciPy` 的隱式積分法 **`Radau`** 進行求解，並以 **`brentq`** 掃描求根法精準找出 $Q_g(T) - Q_r(T) = 0$ 的穩態交點。

---

## 3. 安裝與使用方式

### 執行環境
* Python 3.8 以上版本（建議使用 Windows PowerShell 或 macOS Terminal）

### 安裝步驟
1. 下載或 clone 本專案至本機資料夾。
2. 在終端機執行以下指令安裝必要套件：
   ```bash
   pip install numpy scipy matplotlib streamlit pandas
   
### 操作方式
在終端機切換至 app.py 所在目錄，執行：python -m streamlit run app.py
瀏覽器將自動開啟互動介面（預設網址 http://localhost:8501）。
使用左側邊欄的滑桿調整操作參數（$q, C_{A0}, T_0, T_c, UA$）與初始條件，右側即會即時更新預警燈號、指標數據與三張分析圖表。

---

## 4. 執行成果展示(請在此處貼上你的實際執行截圖，建議包含以下兩個案例)

* **案例一：安全穩定操作**（預設參數：$T_c = 300\text{ K}, UA = 5.0\times 10^4\text{ J/(min}\cdot\text{K)}$）
  1. **動態響應圖**：
     ![動態響應](screenshots/safe_1_dynamic.png)
  2. **發熱/移熱曲線**：
     ![發熱移熱](screenshots/safe_2_heat.png)
  3. **相平面軌跡**：
     ![相平面](screenshots/safe_3_phase.png)
  4. **數據匯出**：
     ![數據匯出](screenshots/safe_4_data.png)

* **案例二：熱失控警報觸發**（調高冷卻水溫至 $T_c = 310\text{ K}$ 或降低 $UA = 3.0\times 10^4\text{ J/(min}\cdot\text{K)}$）
  1. **動態響應圖**：
     ![動態響應](screenshots/danger_1_dynamic.png)
  2. **發熱/移熱曲線**：
     ![發熱移熱](screenshots/danger_2_heat.png)
  3. **相平面軌跡**：
     ![相平面](screenshots/danger_3_phase.png)
  4. **數據匯出**：
     ![數據匯出](screenshots/danger_4_data.png)

---

## 5. 程式架構說明
本專題將完整功能整合於單一主程式 `app.py` 中，並依功能與理論原理明確劃分為四個邏輯區塊：

| 區塊 | 主要類別 / 函式 | 對應理論與功能說明 |
| :--- | :--- | :--- |
| **1. 物理與化學模型層** | `CSTRParams`<br>`arrhenius_k()`<br>`cstr_odes()`<br>`heat_generation()`<br>`heat_removal()` | 使用 `@dataclass` 封裝所有物性與操作參數；實作 Arrhenius 速率式、耦合質量與能量平衡 ODEs，以及穩態發熱/移熱函數。 |
| **2. 數值計算與預警引擎** | `simulate_dynamic()`<br>`find_steady_states()`<br>`analyze_runaway()` | 呼叫 `solve_ivp(..., method='Radau')` 求解剛性 ODEs；使用 `brentq` 搜尋 $Q_g = Q_r$ 交點；利用 `np.gradient` 計算升溫速率與 TMR 並判定警報等級。 |
| **3. 視覺化繪圖層** | `plot_dynamic_response()`<br>`plot_heat_curves()`<br>`plot_phase_plane()` | 使用 `Matplotlib` 繪製溫度/轉化率時間響應圖、$Q_g$ vs $Q_r$ 多重穩態標註圖，以及包含向量場的相平面軌跡圖。 |
| **4. 使用者介面層** | `main()` | 透過 `Streamlit` 建立左側參數滑桿、頂部預警卡片、分頁圖表展示區，以及 `Pandas` CSV 數據下載按鈕。 |

---

## 6. 參考資料來源
1. Fogler, H. S. (2020). *Elements of Chemical Reaction Engineering* (6th ed.). Pearson. (Chapter 11–13: Nonisothermal Reactor Design & Multiple Steady States)
2. SciPy Documentation: `scipy.integrate.solve_ivp` — [https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html)
3. Streamlit Documentation — [https://docs.streamlit.io/](https://docs.streamlit.io/)
4. 台大化工系「化學反應工程」課程講義（非等溫 CSTR 能量平衡與熱失控分析）。