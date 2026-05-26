#-----------------------------------------------------------------------------------------#
#---------------------------------- Direct Configuration ---------------------------------#
#-----------------------------------------------------------------------------------------#

#------------------------------------- Load Packages -------------------------------------#
import numpy as np
from numpy.fft import rfft, rfftfreq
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
    f_fft = rfftfreq(n, fs)

    # Get forcing frequency index
    idx = np.argmin(np.abs(f_fft - f))

    # Calculate FFT of microphone signals
    sp = rfft(p, axis=0)
    p_hat = 2/n * sp[idx, :]

    # Calculate incident, reflected and transmitted amplitude
    pr, pi_ = np.linalg.lstsq(A, p_hat[:3], rcond=None)[0]
    pt, p0  = np.linalg.lstsq(A, p_hat[3:6], rcond=None)[0]

    # Calculate reflection, transmission and back-reflection from the termination
    R = pr/pi_
    T = pt/pi_
    C = p0/pi_

    return pi_, T, R, C

def ComputeSpectrum(path, f):
    # Open data file
    data = loadmat(path)

    # Get sampling frequency
    fs = float(data["sampling_rate"].ravel()[0])

    # Get physical pressure (microphone signal multiplied by callibration coefficient)
    cal = float(data["cal_coef_mic"].ravel()[6])
    p = data["mic_data"][int(2*fs):int(10*fs), 6] * cal

    # Get frequency vector
    n = len(p)
    f_fft = rfftfreq(n, fs)

    # Get cutoff frequency index
    idx = np.argmin(np.abs(f_fft - f))

    # Calculate FFT of inside microphone signal
    sp = rfft(p)
    p_hat = (2/n) * sp

    return f_fft[1:idx], p_hat[1:idx]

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
folder = "/Volumes/Alexander/SynchronizationDrivenAcoustics/Data/DirectConfiguration/AmplitudeSweep/20241126_"
N      = 61
M_amp  = 76
M_fl   = 51
f_c    = 1133
Df     = 15
f_vec  = np.linspace(f_c-Df, f_c+Df, N)
a_vec  = np.linspace(0.5, 2.0, M_amp)
fl_vec = np.linspace(8.5, 9.5, M_fl)

# Generate the entire map
ROOT_DC = Path(__file__).resolve().parent
amp_file = ROOT_DC / "AmplitudeSweep.npz"
if os.path.isfile(amp_file):
    print("Post-processed data exists. Loading now.")
    amp_data = np.load(amp_file)
    s_smap_exp = amp_data["s_smap_exp"]
    T_smap_exp = amp_data["T_smap_exp"]
    R_smap_exp = amp_data["R_smap_exp"]
    C_smap_exp = amp_data["C_smap_exp"]
else:
    print("Post-processed data does not exist. Post-processing now.")
    s_smap_exp = np.zeros((N, M_amp), dtype=complex)
    T_smap_exp = np.zeros((N, M_amp), dtype=complex)
    R_smap_exp = np.zeros((N, M_amp), dtype=complex)
    C_smap_exp = np.zeros((N, M_amp), dtype=complex)
    def _amp_task(i, j):
        f = f_vec[i]
        amp = a_vec[j]
        flow_rate = 9.0
        path = f"{folder}flow={flow_rate:.4f}_Exc=1_frq={f:.2f}Hz_ampl={amp:.3f}_1.mat"
        return i, j, computeS(path, f)
    with ThreadPoolExecutor() as executor:
        futs = [executor.submit(_amp_task, i, j)
                for i in range(N) for j in range(M_amp)]
        for fut in as_completed(futs):
            i, j, (s_, T_, R_, C_) = fut.result()
            s_smap_exp[i,j] = s_
            T_smap_exp[i,j] = T_
            R_smap_exp[i,j] = R_
            C_smap_exp[i,j] = C_
    os.makedirs(os.path.dirname(amp_file), exist_ok=True)
    np.savez(amp_file,
        s_smap_exp=s_smap_exp,
        T_smap_exp=T_smap_exp,
        R_smap_exp=R_smap_exp,
        C_smap_exp=C_smap_exp)

# Separate two representative amplitudes
# First one including the invisibility point
amp_high = 1.56
idx_high = np.argmin(np.abs(a_vec - amp_high))
s_high_s_exp = s_smap_exp[:, idx_high]
T_high_s_exp = T_smap_exp[:, idx_high]
R_high_s_exp = R_smap_exp[:, idx_high]
C_high_s_exp = C_smap_exp[:, idx_high]
# The second one being superradiant
amp_low = 1.26
idx_low = np.argmin(np.abs(a_vec - amp_low))
s_low_s_exp = s_smap_exp[:, idx_low]
T_low_s_exp = T_smap_exp[:, idx_low]
R_low_s_exp = R_smap_exp[:, idx_low]
C_low_s_exp = C_smap_exp[:, idx_low]

#--------------------------------------- Flow Sweep --------------------------------------#
folder = "/Volumes/Alexander/SynchronizationDrivenAcoustics/DirectConfiguration/FlowSweep/20241126_"

# Generate the entire map
flow_file = ROOT_DC / "FlowSweep.npz"
if os.path.isfile(flow_file):
    print("Post-processed data exists. Loading now.")
    flow_data = np.load(flow_file)
    s_flmap_exp = flow_data["s_flmap_exp"]
    T_flmap_exp = flow_data["T_flmap_exp"]
    R_flmap_exp = flow_data["R_flmap_exp"]
    C_flmap_exp = flow_data["C_flmap_exp"]
else:
    print("Post-processed data does not exist. Post-processing now.")
    s_flmap_exp = np.zeros((N, M_fl), dtype=complex)
    T_flmap_exp = np.zeros((N, M_fl), dtype=complex)
    R_flmap_exp = np.zeros((N, M_fl), dtype=complex)
    C_flmap_exp = np.zeros((N, M_fl), dtype=complex)
    def _flow_task(i, j):
        f = f_vec[i]
        amp = 1.56
        flow_rate = fl_vec[j]
        path = f"{folder}flow={flow_rate:.4f}_Exc=1_frq={f:.2f}Hz_ampl={amp:.3f}_1.mat"
        return i, j, computeS(path, f)
    with ThreadPoolExecutor() as executor:
        futs = [executor.submit(_flow_task, i, j)
                for i in range(N) for j in range(M_fl)]
        for fut in as_completed(futs):
            i, j, (s_, T_, R_, C_) = fut.result()
            s_flmap_exp[i,j] = s_
            T_flmap_exp[i,j] = T_
            R_flmap_exp[i,j] = R_
            C_flmap_exp[i,j] = C_
    os.makedirs(os.path.dirname(flow_file), exist_ok=True)
    np.savez(flow_file,
        s_flmap_exp=s_flmap_exp,
        T_flmap_exp=T_flmap_exp,
        R_flmap_exp=R_flmap_exp,
        C_flmap_exp=C_flmap_exp)

# Separate two representative flow rates
# First one below the invisibility point
flow_rate_low = 8.94
idx_fl_low = np.argmin(np.abs(fl_vec - flow_rate_low))
s_low_fl_exp  = s_flmap_exp[:, idx_fl_low]
T_low_fl_exp  = T_flmap_exp[:, idx_fl_low]
R_low_fl_exp  = R_flmap_exp[:, idx_fl_low]
C_low_fl_exp  = C_flmap_exp[:, idx_fl_low]
# The second one above the invisibility point
flow_rate_high = 9.02
idx_fl_high = np.argmin(np.abs(fl_vec - flow_rate_high))
s_high_fl_exp = s_flmap_exp[:, idx_fl_high]
T_high_fl_exp = T_flmap_exp[:, idx_fl_high]
R_high_fl_exp = R_flmap_exp[:, idx_fl_high]
C_high_fl_exp = C_flmap_exp[:, idx_fl_high]

#--------------------------------------- Zero Flow ---------------------------------------#
folder = "/Volumes/Alexander/SynchronizationDrivenAcoustics/DirectConfiguration/NoFlow/20241126_"

noflow_file = ROOT_DC / "NoFlow.npz"
if os.path.isfile(noflow_file):
    print("Post-processed data exists. Loading now.")
    noflow_data = np.load(noflow_file)
    s_noflow_exp = noflow_data["s_noflow_exp"]
    T_noflow_exp = noflow_data["T_noflow_exp"]
    R_noflow_exp = noflow_data["R_noflow_exp"]
    C_noflow_exp = noflow_data["C_noflow_exp"]
else:
    print("Post-processed data does not exist. Post-processing now.")
    s_noflow_exp = np.zeros(N, dtype=complex)
    T_noflow_exp = np.zeros(N, dtype=complex)
    R_noflow_exp = np.zeros(N, dtype=complex)
    C_noflow_exp = np.zeros(N, dtype=complex)
    def _noflow_task(i):
        f = f_vec[i]
        amp = 1.56
        path = f"{folder}flow=0.0000_Exc=1_frq={f:.2f}Hz_ampl={amp:.3f}_1.mat"
        return i, computeS(path, f)
    with ThreadPoolExecutor() as executor:
        futs = [executor.submit(_noflow_task, i) for i in range(N)]
        for fut in as_completed(futs):
            i, (s_, T_, R_, C_) = fut.result()
            s_noflow_exp[i] = s_
            T_noflow_exp[i] = T_
            R_noflow_exp[i] = R_
            C_noflow_exp[i] = C_
    os.makedirs(os.path.dirname(noflow_file), exist_ok=True)
    np.savez(noflow_file,
        s_noflow_exp=s_noflow_exp,
        T_noflow_exp=T_noflow_exp,
        R_noflow_exp=R_noflow_exp,
        C_noflow_exp=C_noflow_exp)

#---------------------------------- Frequency Spectrum -----------------------------------#
folder = "/Volumes/Alexander/SynchronizationDrivenAcoustics/DirectConfiguration/AmplitudeSweep/20241126_"
f_cutoff = 5000

sp_file = ROOT_DC / "Spectrum.npz"
if os.path.isfile(sp_file):
    print("Post-processed data exists. Loading now.")
    sp_data = np.load(sp_file)
    f_sp_exp = sp_data["f_sp_exp"]
    sp_frmap_exp = sp_data["sp_frmap_exp"]
else:
    print("Post-processed data does not exist. Post-processing now.")
    f_sp_exp = np.zeros(int(f_cutoff/(1/8)))
    sp_frmap_exp = np.zeros((int(f_cutoff/(1/8)), N), dtype=complex)
    def _sp_task(i):
        f = f_vec[i]
        amp = amp_high
        flow_rate = 9.0
        path = f"{folder}flow={flow_rate:.4f}_Exc=1_frq={f:.2f}Hz_ampl={amp:.3f}_1.mat"
        return i, ComputeSpectrum(path, f_cutoff)
    with ThreadPoolExecutor() as executor:
        futs = [executor.submit(_sp_task, i) for i in range(N)]
        for fut in as_completed(futs):
            i, (f_sp, sp_) = fut.result()
            if i == 0:
                f_sp_exp[:] = f_sp
            sp_frmap_exp[:, i] = sp_
    os.makedirs(os.path.dirname(sp_file), exist_ok=True)
    np.savez(sp_file,
        f_sp_exp=f_sp_exp,
        sp_frmap_exp=sp_frmap_exp)

#-----------------------------------------------------------------------------------------#
#--------------------------------- Scattering Simulation ---------------------------------#
#-----------------------------------------------------------------------------------------#

#----------------------------------- System Parameters -----------------------------------#
D11 = 0.935*np.exp(0.676j)                 # Reflection direct pathway
D21 = 0.07*np.exp(-2.066j)                 # Transmission direct pathway
p0  = 185                                  # Unperturbed limit cycle pressure (Pa)
f0  = 1132.176                             # Unperturbed limit cycle frequency (Hz)
mu  = 0.233                                # Nonlinearity coefficient
kappa  = 0.389                             # Coupling coefficient waveguide to limit cycle
kappa_t = 0.027                            # Coupling coefficient limit cycle to waveguide

#--------------------------------- Simulation Parameters ---------------------------------#
def make_solution(i, s, Omega):
    return SolutionStruct(
        P(D11, D21, mu, kappa, kappa_t, s, Omega),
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
Solution_high_s_thy = [None]*N
for i in range(N):                          # Initialize the solution structs
    s = np.abs(s_high_s_exp[i])/p0          # Calculate the normalized excitation amplitude
    Omega = f_vec[i]/f0                     # Calculate the normalized excitation frequency
    Solution_high_s_thy[i] = make_solution(i, s, Omega)

GenerateSolution(Solution_high_s_thy, SelfOscillator)  # Solve the ODE for different parameters
T_high_s_thy = np.array([sol.T for sol in Solution_high_s_thy])  # Get transmission vector for plotting
R_high_s_thy = np.array([sol.R for sol in Solution_high_s_thy])  # Get reflection vector for plotting

#................................ Low excitation amplitude ...............................#
Solution_low_s_thy = [None]*N
for i in range(N):                          # Fill the vector of parameter tuples
    s = np.abs(s_low_s_exp[i])/p0           # Calculate the normalized excitation amplitude
    Omega = f_vec[i]/f0                     # Calculate the normalized excitation frequency
    Solution_low_s_thy[i] = make_solution(i, s, Omega)

GenerateSolution(Solution_low_s_thy, SelfOscillator)  # Solve the ODE for different parameters
T_low_s_thy = np.array([sol.T for sol in Solution_low_s_thy])   # Get transmission vector for plotting
R_low_s_thy = np.array([sol.R for sol in Solution_low_s_thy])   # Get reflection vector for plotting

#--------------------------------------- Flow Sweep --------------------------------------#

#.................................... High volume flow ...................................#
Solution_high_fl_thy = [None]*N
for i in range(N):                          # Fill the vector of parameter tuples
    s = np.abs(s_high_fl_exp[i])/p0         # Calculate the normalized excitation amplitude
    Omega = f_vec[i]/(f0+1.1)              # Calculate the normalized excitation frequency
    Solution_high_fl_thy[i] = make_solution(i, s, Omega)

GenerateSolution(Solution_high_fl_thy, SelfOscillator)  # Solve the ODE for different parameters
T_high_fl_thy = np.array([sol.T for sol in Solution_high_fl_thy]) # Get transmission vector for plotting
R_high_fl_thy = np.array([sol.R for sol in Solution_high_fl_thy]) # Get reflection vector for plotting

#.................................... Low volume flow ....................................#
Solution_low_fl_thy = [None]*N
for i in range(N):                          # Fill the vector of parameter tuples
    s = np.abs(s_low_fl_exp[i])/p0          # Calculate the normalized excitation amplitude
    Omega = f_vec[i]/(f0-1.0)              # Calculate the normalized excitation frequency
    Solution_low_fl_thy[i] = make_solution(i, s, Omega)

GenerateSolution(Solution_low_fl_thy, SelfOscillator)  # Solve the ODE for different parameters
T_low_fl_thy = np.array([sol.T for sol in Solution_low_fl_thy])  # Get transmission vector for plotting
R_low_fl_thy = np.array([sol.R for sol in Solution_low_fl_thy])  # Get reflection vector for plotting

#--------------------------------------- Zero Flow ---------------------------------------#
Solution_noflow_thy = [None]*N
for i in range(N):                          # Fill the vector of parameter tuples
    s = np.abs(s_noflow_exp[i])/p0          # Calculate the normalized excitation amplitude
    Omega = f_vec[i]/f0                     # Calculate the normalized excitation frequency
    Solution_noflow_thy[i] = make_solution(i, s, Omega)

GenerateSolution(Solution_noflow_thy, Resonator)       # Solve the ODE for different parameters
T_noflow_thy = np.array([sol.T for sol in Solution_noflow_thy])  # Get transmission vector for plotting
R_noflow_thy = np.array([sol.R for sol in Solution_noflow_thy])  # Get reflection vector for plotting

direct_configuration_run = True
