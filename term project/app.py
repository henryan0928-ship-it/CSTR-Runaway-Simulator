import streamlit as st
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from dataclasses import dataclass
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

# ==========================================
# 1. 物理與化學模型層 (Physics & Chemistry Model)
# ==========================================
@dataclass
class CSTRParams:
    """定義非等溫 CSTR 的物理與操作參數"""
    # 反應動力學參數 (Arrhenius)
    k0: float = 7.2e10        # 指前因子 (1/min)
    Ea_R: float = 8750.0      # 活化能 / 氣體常數 Ea/R (K)
    dH_r: float = -5.0e4      # 反應熱 ΔHr (J/mol), 負值代表放熱反應
    
    # 流體物性與反應器幾何參數
    rho: float = 1000.0       # 密度 (g/L 或 kg/m^3)
    Cp: float = 0.239         # 比熱 (J/(g·K))
    V: float = 100.0          # 反應器體積 (L)
    
    # 操作參數 (使用者可在 UI 調整)
    q: float = 100.0          # 體積流率 (L/min) -> 滯留時間 τ = V/q = 1 min
    C_A0: float = 1.0         # 進料濃度 (mol/L)
    T_0: float = 350.0        # 進料溫度 (K)
    T_c: float = 300.0        # 冷卻夾套溫度 (K)
    UA: float = 5.0e4         # 總熱傳係數 × 熱傳面積 (J/(min·K))
    
    # 安全預警閾值
    T_limit: float = 400.0    # 熱失控警戒溫度 (K)

def arrhenius_k(T, params: CSTRParams):
    """計算反應速率常數 k(T) = k0 * exp(-Ea / RT)"""
    exponent = np.clip(-params.Ea_R / T, -500, 50)
    return params.k0 * np.exp(exponent)

def cstr_odes(t: float, y: list, params: CSTRParams) -> list:
    """
    耦合質量與能量平衡常微分方程組 (ODEs)
    y[0] = C_A (槽內反應物濃度, mol/L)
    y[1] = T   (槽內溫度, K)
    """
    C_A, T = y
    k = arrhenius_k(T, params)
    tau = params.V / params.q
    
    # 1. 質量守恆: dC_A/dt = (1/τ)*(C_A0 - C_A) - k(T)*C_A
    dCAdt = (params.C_A0 - C_A) / tau - k * C_A
    
    # 2. 能量守恆: dT/dt = (1/τ)*(T_0 - T) + (-ΔH_r / ρCp)*k(T)*C_A - (UA / ρVCp)*(T - T_c)
    heat_gen = (-params.dH_r / (params.rho * params.Cp)) * k * C_A
    heat_rem = (params.UA / (params.rho * params.V * params.Cp)) * (T - params.T_c)
    dTdt = (params.T_0 - T) / tau + heat_gen - heat_rem
    
    return [dCAdt, dTdt]

def heat_generation(T, params: CSTRParams):
    """計算穩態條件下的發熱速率曲線 Q_g(T) (S型曲線, 單位: J/min)"""
    tau = params.V / params.q
    k = arrhenius_k(T, params)
    C_A_ss = params.C_A0 / (1.0 + tau * k)
    return (-params.dH_r) * params.V * k * C_A_ss

def heat_removal(T, params: CSTRParams):
    """計算穩態條件下的移熱速率曲線 Q_r(T) (直線, 單位: J/min)"""
    sensible_heat = params.rho * params.q * params.Cp * (T - params.T_0)
    cooling_heat = params.UA * (T - params.T_c)
    return sensible_heat + cooling_heat

# ==========================================
# 2. 數值計算與預警引擎 (Solver & Warning Engine)
# ==========================================
def simulate_dynamic(params: CSTRParams, y0: list, t_end: float = 10.0, num_points: int = 500):
    """使用 Radau 剛性求解器進行動態模擬"""
    t_span = (0.0, t_end)
    t_eval = np.linspace(0.0, t_end, num_points)
    
    sol = solve_ivp(
        fun=lambda t, y: cstr_odes(t, y, params),
        t_span=t_span,
        y0=y0,
        t_eval=t_eval,
        method='Radau',
        rtol=1e-6,
        atol=1e-8
    )
    
    C_A = sol.y[0]
    T = sol.y[1]
    X_A = 1.0 - (C_A / params.C_A0)  # 計算轉化率
    return sol.t, C_A, T, X_A

def find_steady_states(params: CSTRParams, T_min: float = 280.0, T_max: float = 500.0):
    """尋找發熱曲線 Q_g(T) 與移熱曲線 Q_r(T) 的所有交點（穩態操作點）"""
    def diff(T):
        return heat_generation(T, params) - heat_removal(T, params)
    
    T_grid = np.linspace(T_min, T_max, 1000)
    diff_vals = diff(T_grid)
    roots = []
    
    for i in range(len(diff_vals) - 1):
        if diff_vals[i] * diff_vals[i+1] < 0:
            root = brentq(diff, T_grid[i], T_grid[i+1])
            roots.append(root)
            
    return roots

def analyze_runaway(t: np.ndarray, T: np.ndarray, params: CSTRParams) -> dict:
    """熱失控預警分析：計算最高溫、最大升溫速率與發生時間 (TMR)"""
    T_max = float(np.max(T))
    dTdt = np.gradient(T, t)
    max_dTdt_idx = int(np.argmax(dTdt))
    max_dTdt = float(dTdt[max_dTdt_idx])
    tmr = float(t[max_dTdt_idx])
    
    if T_max >= params.T_limit:
        status = "DANGER"
        message = f"🚨 觸發熱失控警報！最高溫達 {T_max:.1f} K（超過上限 {params.T_limit:.1f} K）"
    elif max_dTdt > 20.0:
        status = "WARNING"
        message = f"⚠️ 升溫速率異常警告！最大升溫速率達 {max_dTdt:.1f} K/min"
    else:
        status = "SAFE"
        message = f"✅ 操作安全：系統維持在安全溫度範圍內（最高溫 {T_max:.1f} K）"
        
    return {
        "status": status,
        "message": message,
        "T_max": T_max,
        "max_dTdt": max_dTdt,
        "TMR": tmr
    }

# ==========================================
# 3. 視覺化繪圖層 (Visualizer)
# ==========================================
def plot_dynamic_response(t, C_A, T, X_A, T_limit):
    """圖1：溫度與轉化率隨時間之動態變化"""
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
    
    ax1.plot(t, T, color='crimson', linewidth=2, label='Reactor Temp $T(t)$')
    ax1.axhline(T_limit, color='black', linestyle='--', label=f'Safety Limit ({T_limit} K)')
    ax1.set_ylabel('Temperature (K)', fontsize=11)
    ax1.set_title('Dynamic Response of Non-Isothermal CSTR', fontsize=13, fontweight='bold')
    ax1.grid(True, alpha=0.3)
    ax1.legend(loc='best')
    
    ax2.plot(t, X_A, color='royalblue', linewidth=2, label='Conversion $X_A(t)$')
    ax2.set_xlabel('Time (min)', fontsize=11)
    ax2.set_ylabel('Conversion $X_A$', fontsize=11)
    ax2.set_ylim(-0.05, 1.05)
    ax2.grid(True, alpha=0.3)
    ax2.legend(loc='best')
    
    plt.tight_layout()
    return fig

def plot_heat_curves(params: CSTRParams, steady_states: list):
    """圖2：發熱速率 Qg(T) 與移熱速率 Qr(T) 曲線及穩態交點"""
    T_range = np.linspace(280, 500, 400)
    Qg = heat_generation(T_range, params) / 1e6  # 換算為 MJ/min
    Qr = heat_removal(T_range, params) / 1e6
    
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(T_range, Qg, color='darkorange', linewidth=2.5, label='Heat Generation $Q_g(T)$')
    ax.plot(T_range, Qr, color='teal', linewidth=2.5, linestyle='--', label='Heat Removal $Q_r(T)$')
    
    for idx, T_ss in enumerate(steady_states):
        Q_ss = heat_generation(T_ss, params) / 1e6
        ax.scatter(T_ss, Q_ss, color='red', s=80, zorder=5)
        ax.annotate(f'SS {idx+1}\n({T_ss:.1f} K)', xy=(T_ss, Q_ss),
                    xytext=(T_ss, Q_ss + 0.15 * np.max(Qg)),
                    ha='center', fontsize=9, fontweight='bold',
                    arrowprops=dict(arrowstyle='->', color='gray'))
        
    ax.set_xlabel('Reactor Temperature $T$ (K)', fontsize=11)
    ax.set_ylabel('Heat Rate (MJ/min)', fontsize=11)
    ax.set_title('Steady-State Analysis ($Q_g$ vs. $Q_r$)', fontsize=13, fontweight='bold')
    ax.grid(True, alpha=0.3)
    ax.legend(loc='best')
    plt.tight_layout()
    return fig

def plot_phase_plane(params: CSTRParams, T_traj, CA_traj, steady_states):
    """圖3：相平面軌跡圖 (T vs C_A) 與向量場"""
    fig, ax = plt.subplots(figsize=(7, 5))
    
    T_grid, CA_grid = np.meshgrid(np.linspace(290, 480, 18), np.linspace(0, params.C_A0 * 1.1, 18))
    dT = np.zeros_like(T_grid)
    dCA = np.zeros_like(CA_grid)
    
    for i in range(T_grid.shape[0]):
        for j in range(T_grid.shape[1]):
            res = cstr_odes(0, [CA_grid[i, j], T_grid[i, j]], params)
            dCA[i, j], dT[i, j] = res[0], res[1]
            
    magnitude = np.hypot(dT, dCA) + 1e-10
    ax.quiver(T_grid, CA_grid, dT / magnitude, dCA / magnitude, color='lightgray', alpha=0.8)
    
    ax.plot(T_traj, CA_traj, color='purple', linewidth=2.5, label='Dynamic Trajectory')
    ax.scatter(T_traj[0], CA_traj[0], color='green', s=100, zorder=5, label='Start $(T(0), C_A(0))$')
    ax.scatter(T_traj[-1], CA_traj[-1], color='red', marker='X', s=120, zorder=5, label='End State')
    
    ax.set_xlabel('Temperature $T$ (K)', fontsize=11)
    ax.set_ylabel('Concentration $C_A$ (mol/L)', fontsize=11)
    ax.set_title('Phase Plane Trajectory & Vector Field', fontsize=13, fontweight='bold')
    ax.grid(True, alpha=0.3)
    ax.legend(loc='best')
    plt.tight_layout()
    return fig

# ==========================================
# 4. 使用者介面層 (Streamlit Web App)
# ==========================================
def main():
    st.set_page_config(page_title="CSTR 熱失控預警系統", layout="wide")
    st.title("🔥 非等溫 CSTR 動態模擬與熱失控預警系統")
    st.markdown("透過耦合質量與能量平衡常微分方程 (ODEs)，即時模擬放熱反應器的動態行為、多重穩態與熱失控邊界。")

    # 左側邊欄：參數控制滑桿
    st.sidebar.header("⚙️ 反應器操作參數")
    q = st.sidebar.slider("體積流率 q (L/min)", 50.0, 200.0, 100.0, 5.0)
    C_A0 = st.sidebar.slider("進料濃度 C_A0 (mol/L)", 0.5, 2.0, 1.0, 0.1)
    T_0 = st.sidebar.slider("進料溫度 T_0 (K)", 300.0, 400.0, 350.0, 5.0)
    T_c = st.sidebar.slider("冷卻夾套溫度 T_c (K)", 270.0, 350.0, 300.0, 2.0)
    UA = st.sidebar.slider("熱傳能力 UA (×10⁴ J/min·K)", 1.0, 10.0, 5.0, 0.5) * 1e4
    T_limit = st.sidebar.number_input("安全上限溫度 T_limit (K)", value=400.0, step=10.0)

    st.sidebar.header("⏱️ 初始條件與模擬時間")
    CA_init = st.sidebar.slider("初始濃度 C_A(0) (mol/L)", 0.0, 2.0, 0.5, 0.1)
    T_init = st.sidebar.slider("初始溫度 T(0) (K)", 280.0, 450.0, 350.0, 5.0)
    t_end = st.sidebar.slider("模擬時間 (min)", 2.0, 20.0, 10.0, 1.0)

    # 建立參數物件並執行模擬
    params = CSTRParams(q=q, C_A0=C_A0, T_0=T_0, T_c=T_c, UA=UA, T_limit=T_limit)
    t, C_A, T, X_A = simulate_dynamic(params, y0=[CA_init, T_init], t_end=t_end)
    steady_states = find_steady_states(params)
    warning = analyze_runaway(t, T, params)

    # 頂部預警狀態顯示
    if warning["status"] == "DANGER":
        st.error(warning["message"])
    elif warning["status"] == "WARNING":
        st.warning(warning["message"])
    else:
        st.success(warning["message"])

    # 關鍵指標卡片
    col1, col2, col3, col4 = st.columns(4)
    col1.metric("最高溫度 $T_{max}$", f"{warning['T_max']:.1f} K")
    col2.metric("最大升溫速率 $(dT/dt)_{max}$", f"{warning['max_dTdt']:.1f} K/min")
    col3.metric("達最大速率時間 (TMR)", f"{warning['TMR']:.2f} min")
    col4.metric("偵測到穩態點數量", f"{len(steady_states)} 個")

    # 圖表展示區
    tab1, tab2, tab3, tab4 = st.tabs(["📈 動態響應圖", "⚖️ 發熱/移熱曲線", "🌀 相平面軌跡", "💾 數據匯出"])

    with tab1:
        st.pyplot(plot_dynamic_response(t, C_A, T, X_A, T_limit))

    with tab2:
        st.pyplot(plot_heat_curves(params, steady_states))
        if len(steady_states) == 3:
            st.info("偵測到**多重穩態 (Multiple Steady States)**：中間的穩態點為不穩定點，系統受到微擾後將跳躍至低溫熄火點或高溫失控點。")

    with tab3:
        st.pyplot(plot_phase_plane(params, T, C_A, steady_states))

    with tab4:
        df = pd.DataFrame({"Time (min)": t, "C_A (mol/L)": C_A, "Temperature (K)": T, "Conversion X_A": X_A})
        st.dataframe(df.head(20))
        csv = df.to_csv(index=False).encode('utf-8')
        st.download_button("📥 下載完整模擬數據 (CSV)", data=csv, file_name="cstr_simulation.csv", mime="text/csv")

if __name__ == "__main__":
    main()