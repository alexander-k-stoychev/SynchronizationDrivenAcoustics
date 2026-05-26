#-----------------------------------------------------------------------------------------#
#------------------------------- Side Branch Configuration -------------------------------#
#-----------------------------------------------------------------------------------------#

#------------------------------------- Load Packages -------------------------------------#
import numpy as np
from scipy.integrate import solve_ivp
from scipy.io import loadmat
from concurrent.futures import ThreadPoolExecutor, as_completed
import os
from pathlib import Path

#-------------------------------------- Local Types --------------------------------------#
class P:                                    # Parameter struct
    __slots__ = ['D11','D21','mu','kappa','kappa_t','s','Omega']
    def __init__(self,D11,D21,mu,kappa,kappa_t,s,Omega):
        self.D11 = complex(D11)             # Reflection direct pathway
        self.D21 = complex(D21)             # Transmission direct pathway
        self.mu = float(mu)                 # Nonlinearity coefficient
        self.kappa = float(kappa)           # Coupling coefficient waveguide to limit cycle
        self.kappa_t = float(kappa_t)       # Coupling coefficient limit cycle to waveguide
        self.s = float(s)                   # Normalized excitation amplitude
        self.Omega = float(Omega)           # Normalized excitation frequency

class SolutionStruct:                       # Solution struct
    def __init__(self,p,i,n_e,event_times,event_states,state,record,j,t,a,a0,da,R,T):
        self.p = p                          # Simulation parameters
        self.i = i                          # Simulation ID
        self.n_e = n_e                      # Running number of zero crossings
        self.event_times = event_times      # Time stamps of the last three zero crossings
        self.event_states = event_states    # State at the last three zero crossings
        self.state = state                  # Steady state: (non)oscillatory or unconverged
        self.record = record                # Record the solution in t and a
        self.j = j                          # Solution step counter
        self.t = t                          # Time vector for the steady state solution
        self.a = a                          # Steady state solution for the complex amp.
        self.a0 = a0                        # Fourier component of the complex amp. at Omega
        self.da = da                        # Time derivative of the complex amplitude
        self.R = R                          # Reflection coefficient at Omega
        self.T = T                          # Transmission coefficient at Omega

#------------------------------------ Local Functions ------------------------------------#
def computeS(path, f):

    # Constants
    c = 345
    omega = 2*np.pi*f
    k = omega/c

    # Microphone Distances
    x1 = 118e-3
    x2 = 173e-3
    x3 = 303e-3

    # Define propagation matrix
    A = np.array([
        [np.exp(-1j*k*x1), np.exp(1j*k*x1)],
        [np.exp(-1j*k*x2), np.exp(1j*k*x2)],
        [np.exp(-1j*k*x3), np.exp(1j*k*x3)]
    ])

    # Open data file
    data = loadmat(path)

    # Get sampling frequency
    fs = float(data["sampling_rate"].ravel()[0])

    # Get physical pressure (microphone signal multiplied by callibration coefficient)
    cal = data["cal_coef_mic"].ravel()[:6]
    p = data["mic_data"][int(2*fs):int(10*fs), :6] * cal

    # Get frequency vector
    n = p.shape[0]
    f_fft = np.fft.rfftfreq(n, 1/fs)

    # Get forcing frequency index
    idx = np.argmin(np.abs(f_fft - f))

    # Calculate FFT of microphone signals
    sp = np.fft.rfft(p, axis=0)
    p_hat = 2/n * sp[idx, :]

    # Calculate incident, reflected and transmitted amplitude
    pr, pi_ = np.linalg.lstsq(A, p_hat[:3], rcond=None)[0]
    pt, p0  = np.linalg.lstsq(A, p_hat[3:6], rcond=None)[0]

    # Calculate reflection, transmission and back-reflection from the termination
    R = pr/pi_
    T = pt/pi_
    C = p0/pi_

    return pi_, T, R, C

def SelfOscillator(t, a, p):               # Self-oscillator equation
    mu, kappa, s, Omega = p.mu, p.kappa, p.s, p.Omega
    da = (1j*(1-Omega**2)/(2*Omega) +
        mu/2*(1-abs(a)**2)/(1+abs(a)**2)
        )*a - 1j/(2*Omega)*kappa*s
    return da

def Resonator(t, a, p):                    # Resonator equation
    mu, kappa, s, Omega = p.mu, p.kappa, p.s, p.Omega
    da = (1j*(1-Omega**2)/(2*Omega) - mu)*a - \
        1j/(2*Omega)*kappa*s
    return da

def GenerateSolution(Solution, equation):   # Solve the family of parametrized ODEs
    Np = 1024                               # Number of recording points
    tmax = 1e5                              # Maximum integration time
    chunk = 500.0                           # Integration chunk length

    def solve_single(sol):
        p = sol.p

        def rhs(t, y):                      # Real-valued RHS closure
            a = complex(y[0], y[1])
            da = equation(t, a, p)
            return [da.real, da.imag]

        def phase_event(t, y):              # imag(a) = 0 with positive direction
            return y[1]
        phase_event.direction = 1
        phase_event.terminal = False

        y = [1.0, 0.0]                     # Initial state [re, im]
        t_now = 0.0

        # State for period detection
        event_times  = []                   # Phase-zero crossing times (global)
        event_states = []                   # States at those crossings

        while t_now < tmax:
            t_end = min(t_now + chunk, tmax)

            result = solve_ivp(
                rhs, (t_now, t_end), y,
                method='RK45',
                events=phase_event,
                atol=1e-12, rtol=1e-12,
                dense_output=True)

            # Check for synchronized state: derivative near zero at end of chunk
            a_end = complex(result.y[0,-1], result.y[1,-1])
            da_end = equation(result.t[-1], a_end, p)
            if abs(da_end) < 1e-12:         # Equilibrium found
                sol.state = "synchronized"
                sol.a0 = a_end
                sol.R = p.D11 + p.kappa_t/p.s * sol.a0
                sol.T = p.D21 + p.kappa_t/p.s * sol.a0
                return

            # Collect phase-zero crossings from this chunk
            t_ev = result.t_events[0]
            for k in range(len(t_ev)):
                yy = result.sol(t_ev[k])
                a_ev = complex(yy[0], yy[1])
                event_times.append(t_ev[k])
                event_states.append(a_ev)

            # Check for converged period from last 3 crossings
            if len(event_times) >= 3:
                t2 = event_times[-1]
                t1 = event_times[-2]
                t0 = event_times[-3]
                a2 = event_states[-1]
                a1 = event_states[-2]
                a0_ = event_states[-3]
                current_period  = t2 - t1
                previous_period = t1 - t0
                delta_period = abs(current_period - previous_period)
                delta_state  = abs((a2 - a1) - (a1 - a0_))

                if delta_period < 1e-8 and delta_state < 1e-8:
                    # Period has converged, record one more full period
                    t_start = t2
                    t_rec_end = t2 + current_period
                    # Integrate one more period with dense output if needed
                    if t_rec_end > result.t[-1]:
                        rec = solve_ivp(
                            rhs, (result.t[-1], t_rec_end + 1.0),
                            [result.y[0,-1], result.y[1,-1]],
                            method='RK45',
                            atol=1e-12, rtol=1e-12,
                            dense_output=True)
                        def interp(tm):
                            if tm <= result.t[-1]:
                                return result.sol(tm)
                            else:
                                return rec.sol(tm)
                    else:
                        def interp(tm):
                            return result.sol(tm)
                    t_rec = np.linspace(t_start, t_rec_end, Np)
                    a_rec = np.empty(Np, dtype=complex)
                    for m in range(Np):
                        yy = interp(t_rec[m])
                        a_rec[m] = complex(yy[0], yy[1])
                    sol.t = t_rec
                    sol.a = a_rec
                    sol.a0 = np.mean(a_rec)  # Zero-frequency Fourier component
                    sol.state = "unsynchronized"
                    sol.R = p.D11 + p.kappa_t/p.s * sol.a0
                    sol.T = p.D21 + p.kappa_t/p.s * sol.a0
                    return

            # Advance
            y = [result.y[0,-1], result.y[1,-1]]
            t_now = result.t[-1]

        sol.state = "unconverged"

    # Parallel execution
    with ThreadPoolExecutor() as executor:
        futures = [executor.submit(solve_single, sol) for sol in Solution]
        for fut in as_completed(futures):
            fut.result()

#-----------------------------------------------------------------------------------------#
#--------------------------------- Scattering Experiment ---------------------------------#
#-----------------------------------------------------------------------------------------#

#------------------------------------ Amplitude Sweep ------------------------------------#
folder_i = "/Volumes/Alexander/SynchronizationDrivenAcoustics/Data/SideBranchConfiguration/AmplitudeSweep/20241201_"
N       = 61
M_amp_i = 53
M_fl_i  = 51
f_c     = 1133
Df      = 15
f_vec   = np.linspace(f_c-Df, f_c+Df, N)
a_vec_i = np.linspace(1.0, 2.56, M_amp_i)
fl_vec_i = np.linspace(9.5, 10.5, M_fl_i)

# Generate the entire map
ROOT_SBC = Path(__file__).resolve().parent
amp_file_i = ROOT_SBC / "AmplitudeSweep_i.npz"
if os.path.isfile(amp_file_i):
    print("Post-processed data exists. Loading now.")
    amp_data_i = np.load(amp_file_i)
    s_smap_exp_i = amp_data_i["s_smap_exp_i"]
    T_smap_exp_i = amp_data_i["T_smap_exp_i"]
    R_smap_exp_i = amp_data_i["R_smap_exp_i"]
    C_smap_exp_i = amp_data_i["C_smap_exp_i"]
else:
    print("Post-processed data does not exist. Post-processing now.")
    s_smap_exp_i = np.zeros((N, M_amp_i), dtype=complex)
    T_smap_exp_i = np.zeros((N, M_amp_i), dtype=complex)
    R_smap_exp_i = np.zeros((N, M_amp_i), dtype=complex)
    C_smap_exp_i = np.zeros((N, M_amp_i), dtype=complex)
    def _amp_task(i, j):
        f = f_vec[i]
        amp = a_vec_i[j]
        flow_rate = 10.0
        path = f"{folder_i}flow={flow_rate:.4f}_Exc=1_frq={f:.2f}Hz_ampl={amp:.3f}_1.mat"
        return i, j, computeS(path, f)
    with ThreadPoolExecutor() as executor:
        futs = [executor.submit(_amp_task, i, j)
                for i in range(N) for j in range(M_amp_i)]
        for fut in as_completed(futs):
            i, j, (s_, T_, R_, C_) = fut.result()
            s_smap_exp_i[i,j] = s_
            T_smap_exp_i[i,j] = T_
            R_smap_exp_i[i,j] = R_
            C_smap_exp_i[i,j] = C_
    os.makedirs(os.path.dirname(amp_file_i), exist_ok=True)
    np.savez(amp_file_i,
        s_smap_exp_i=s_smap_exp_i,
        T_smap_exp_i=T_smap_exp_i,
        R_smap_exp_i=R_smap_exp_i,
        C_smap_exp_i=C_smap_exp_i)

# Separate two representative amplitudes
# First one including the invisibility point
amp_high_i = 2.5
idx_high_i = np.argmin(np.abs(a_vec_i - amp_high_i))
s_high_s_exp_i = s_smap_exp_i[:, idx_high_i]
T_high_s_exp_i = T_smap_exp_i[:, idx_high_i]
R_high_s_exp_i = R_smap_exp_i[:, idx_high_i]
C_high_s_exp_i = C_smap_exp_i[:, idx_high_i]
# The second one being superradiant
amp_low_i = 2.14
idx_low_i = np.argmin(np.abs(a_vec_i - amp_low_i))
s_low_s_exp_i = s_smap_exp_i[:, idx_low_i]
T_low_s_exp_i = T_smap_exp_i[:, idx_low_i]
R_low_s_exp_i = R_smap_exp_i[:, idx_low_i]
C_low_s_exp_i = C_smap_exp_i[:, idx_low_i]

#--------------------------------------- Flow Sweep --------------------------------------#
folder_i = "/Volumes/Alexander/SynchronizationDrivenAcoustics/SideBranchConfiguration/FlowSweep/20241201_"

# Generate the entire map
flow_file_i = ROOT_SBC / "FlowSweep_i.npz"
if os.path.isfile(flow_file_i):
    print("Post-processed data exists. Loading now.")
    flow_data_i = np.load(flow_file_i)
    s_flmap_exp_i = flow_data_i["s_flmap_exp_i"]
    T_flmap_exp_i = flow_data_i["T_flmap_exp_i"]
    R_flmap_exp_i = flow_data_i["R_flmap_exp_i"]
    C_flmap_exp_i = flow_data_i["C_flmap_exp_i"]
else:
    print("Post-processed data does not exist. Post-processing now.")
    s_flmap_exp_i = np.zeros((N, M_fl_i), dtype=complex)
    T_flmap_exp_i = np.zeros((N, M_fl_i), dtype=complex)
    R_flmap_exp_i = np.zeros((N, M_fl_i), dtype=complex)
    C_flmap_exp_i = np.zeros((N, M_fl_i), dtype=complex)
    def _flow_task(i, j):
        f = f_vec[i]
        amp = 2.5
        flow_rate = fl_vec_i[j]
        path = f"{folder_i}flow={flow_rate:.4f}_Exc=1_frq={f:.2f}Hz_ampl={amp:.3f}_1.mat"
        return i, j, computeS(path, f)
    with ThreadPoolExecutor() as executor:
        futs = [executor.submit(_flow_task, i, j)
                for i in range(N) for j in range(M_fl_i)]
        for fut in as_completed(futs):
            i, j, (s_, T_, R_, C_) = fut.result()
            s_flmap_exp_i[i,j] = s_
            T_flmap_exp_i[i,j] = T_
            R_flmap_exp_i[i,j] = R_
            C_flmap_exp_i[i,j] = C_
    os.makedirs(os.path.dirname(flow_file_i), exist_ok=True)
    np.savez(flow_file_i,
        s_flmap_exp_i=s_flmap_exp_i,
        T_flmap_exp_i=T_flmap_exp_i,
        R_flmap_exp_i=R_flmap_exp_i,
        C_flmap_exp_i=C_flmap_exp_i)

# Separate two representative flow rates
# First one below the invisibility point
flow_rate_low_i = 9.88
idx_fl_low_i = np.argmin(np.abs(fl_vec_i - flow_rate_low_i))
s_low_fl_exp_i  = s_flmap_exp_i[:, idx_fl_low_i]
T_low_fl_exp_i  = T_flmap_exp_i[:, idx_fl_low_i]
R_low_fl_exp_i  = R_flmap_exp_i[:, idx_fl_low_i]
C_low_fl_exp_i  = C_flmap_exp_i[:, idx_fl_low_i]
# The second one above the invisibility point
flow_rate_high_i = 9.94
idx_fl_high_i = np.argmin(np.abs(fl_vec_i - flow_rate_high_i))
s_high_fl_exp_i = s_flmap_exp_i[:, idx_fl_high_i]
T_high_fl_exp_i = T_flmap_exp_i[:, idx_fl_high_i]
R_high_fl_exp_i = R_flmap_exp_i[:, idx_fl_high_i]
C_high_fl_exp_i = C_flmap_exp_i[:, idx_fl_high_i]

#--------------------------------------- Zero Flow ---------------------------------------#
folder_i = "/Volumes/Alexander/SynchronizationDrivenAcoustics/SideBranchConfiguration/NoFlow/20241201_"

noflow_file_i = ROOT_SBC / "NoFlow_i.npz"
if os.path.isfile(noflow_file_i):
    print("Post-processed data exists. Loading now.")
    noflow_data_i = np.load(noflow_file_i)
    s_noflow_exp_i = noflow_data_i["s_noflow_exp_i"]
    T_noflow_exp_i = noflow_data_i["T_noflow_exp_i"]
    R_noflow_exp_i = noflow_data_i["R_noflow_exp_i"]
    C_noflow_exp_i = noflow_data_i["C_noflow_exp_i"]
else:
    print("Post-processed data does not exist. Post-processing now.")
    s_noflow_exp_i = np.zeros(N, dtype=complex)
    T_noflow_exp_i = np.zeros(N, dtype=complex)
    R_noflow_exp_i = np.zeros(N, dtype=complex)
    C_noflow_exp_i = np.zeros(N, dtype=complex)
    def _noflow_task(i):
        f = f_vec[i]
        amp = 2.5
        path = f"{folder_i}flow=0.0000_Exc=1_frq={f:.2f}Hz_ampl={amp:.3f}_1.mat"
        return i, computeS(path, f)
    with ThreadPoolExecutor() as executor:
        futs = [executor.submit(_noflow_task, i) for i in range(N)]
        for fut in as_completed(futs):
            i, (s_, T_, R_, C_) = fut.result()
            s_noflow_exp_i[i] = s_
            T_noflow_exp_i[i] = T_
            R_noflow_exp_i[i] = R_
            C_noflow_exp_i[i] = C_
    os.makedirs(os.path.dirname(noflow_file_i), exist_ok=True)
    np.savez(noflow_file_i,
        s_noflow_exp_i=s_noflow_exp_i,
        T_noflow_exp_i=T_noflow_exp_i,
        R_noflow_exp_i=R_noflow_exp_i,
        C_noflow_exp_i=C_noflow_exp_i)

#-----------------------------------------------------------------------------------------#
#--------------------------------- Scattering Simulation ---------------------------------#
#-----------------------------------------------------------------------------------------#

#----------------------------------- System Parameters -----------------------------------#
D11_i = 0.05*np.exp(-1.362j)               # Reflection direct pathway
D21_i = 0.965*np.exp(0.757j)               # Transmission direct pathway
p0_i  = 270                                # Unperturbed limit cycle pressure (Pa)
f0_i  = 1132.314                           # Unperturbed limit cycle frequency (Hz)
mu_i  = 0.1                                # Nonlinearity coefficient
kappa_i  = 0.383                           # Coupling coefficient waveguide to limit cycle
kappa_t_i = 0.0253                         # Coupling coefficient limit cycle to waveguide

#--------------------------------- Simulation Parameters ---------------------------------#
def make_solution_i(i, s, Omega):
    return SolutionStruct(
        P(D11_i, D21_i, mu_i, kappa_i, kappa_t_i, s, Omega),
        i,                                  # Simulation ID
        0,                                  # Running number of zero crossings
        np.zeros(3),                        # Time stamps of the last three zero crossings
        np.zeros(3, dtype=complex),         # State at the last three zero crossings
        "unconverged",                      # Steady state; (un)synchronized or unconverged
        False,                              # Record the following period in t and a
        0,                                  # Solution step counter
        np.zeros(1024),                     # Time vector for the steady state solution, t
        np.zeros(1024, dtype=complex),      # Steady state solution for the complex amp, a
        0.0j,                               # Fourier component of the complex amp. at Omega
        np.zeros(1, dtype=complex),         # Time derivative of the complex amplitude
        0.0j,                               # Reflection coefficient at Omega
        0.0j,                               # Transmission coefficient at Omega
    )

#------------------------------------ Amplitude Sweep ------------------------------------#

#............................... High excitation amplitude ...............................#
Solution_high_s_thy_i = [None]*N
for i in range(N):                          # Initialize the solution structs
    s = np.abs(s_high_s_exp_i[i])/p0_i      # Calculate the normalized excitation amplitude
    Omega = f_vec[i]/f0_i                   # Calculate the normalized excitation frequency
    Solution_high_s_thy_i[i] = make_solution_i(i, s, Omega)

GenerateSolution(Solution_high_s_thy_i, SelfOscillator)  # Solve the ODE for different parameters
T_high_s_thy_i = np.array([sol.T for sol in Solution_high_s_thy_i])  # Get transmission vector for plotting
R_high_s_thy_i = np.array([sol.R for sol in Solution_high_s_thy_i])  # Get reflection vector for plotting

#................................ Low excitation amplitude ...............................#
Solution_low_s_thy_i = [None]*N
for i in range(N):                          # Fill the vector of parameter tuples
    s = np.abs(s_low_s_exp_i[i])/p0_i       # Calculate the normalized excitation amplitude
    Omega = f_vec[i]/f0_i                   # Calculate the normalized excitation frequency
    Solution_low_s_thy_i[i] = make_solution_i(i, s, Omega)

GenerateSolution(Solution_low_s_thy_i, SelfOscillator)  # Solve the ODE for different parameters
T_low_s_thy_i = np.array([sol.T for sol in Solution_low_s_thy_i])   # Get transmission vector for plotting
R_low_s_thy_i = np.array([sol.R for sol in Solution_low_s_thy_i])   # Get reflection vector for plotting

#--------------------------------------- Flow Sweep --------------------------------------#

#.................................... High volume flow ...................................#
Solution_high_fl_thy_i = [None]*N
for i in range(N):                          # Fill the vector of parameter tuples
    s = np.abs(s_high_fl_exp_i[i])/p0_i     # Calculate the normalized excitation amplitude
    Omega = f_vec[i]/(f0_i+0.7)             # Calculate the normalized excitation frequency
    Solution_high_fl_thy_i[i] = make_solution_i(i, s, Omega)

GenerateSolution(Solution_high_fl_thy_i, SelfOscillator)  # Solve the ODE for different parameters
T_high_fl_thy_i = np.array([sol.T for sol in Solution_high_fl_thy_i]) # Get transmission vector for plotting
R_high_fl_thy_i = np.array([sol.R for sol in Solution_high_fl_thy_i]) # Get reflection vector for plotting

#.................................... Low volume flow ....................................#
Solution_low_fl_thy_i = [None]*N
for i in range(N):                          # Fill the vector of parameter tuples
    s = np.abs(s_low_fl_exp_i[i])/p0_i      # Calculate the normalized excitation amplitude
    Omega = f_vec[i]/(f0_i-1.1)             # Calculate the normalized excitation frequency
    Solution_low_fl_thy_i[i] = make_solution_i(i, s, Omega)

GenerateSolution(Solution_low_fl_thy_i, SelfOscillator)  # Solve the ODE for different parameters
T_low_fl_thy_i = np.array([sol.T for sol in Solution_low_fl_thy_i])  # Get transmission vector for plotting
R_low_fl_thy_i = np.array([sol.R for sol in Solution_low_fl_thy_i])  # Get reflection vector for plotting

#--------------------------------------- Zero Flow ---------------------------------------#
Solution_noflow_thy_i = [None]*N
for i in range(N):                          # Fill the vector of parameter tuples
    s = np.abs(s_noflow_exp_i[i])/p0_i      # Calculate the normalized excitation amplitude
    Omega = f_vec[i]/f0_i                   # Calculate the normalized excitation frequency
    Solution_noflow_thy_i[i] = make_solution_i(i, s, Omega)

GenerateSolution(Solution_noflow_thy_i, Resonator)       # Solve the ODE for different parameters
T_noflow_thy_i = np.array([sol.T for sol in Solution_noflow_thy_i])  # Get transmission vector for plotting
R_noflow_thy_i = np.array([sol.R for sol in Solution_noflow_thy_i])  # Get reflection vector for plotting

side_branch_configuration_run = True
