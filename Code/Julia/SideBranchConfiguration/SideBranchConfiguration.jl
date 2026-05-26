#-----------------------------------------------------------------------------------------#
#------------------------------- Side Branch Configuration -------------------------------#
#-----------------------------------------------------------------------------------------#

#------------------------------------- Load Packages -------------------------------------#
import OrdinaryDiffEqCore.ODEIntegrator
import SciMLBase.FullSpecialize
using DifferentialEquations
using LinearAlgebra
using StructArrays
using Base.Threads
using Parameters
using Printf
using MAT
using FFTW
using JLD

#-------------------------------------- Local Types --------------------------------------#
struct P                                    # Parameter struct
    D11::ComplexF64                         # Reflection direct pathway
    D21::ComplexF64                         # Transmission direct pathway
    μ::Float64                              # Nonlinearity coefficient
    κ::Float64                              # Coupling coefficient waveguide to limit cycle
    κ̃::Float64                              # Coupling coefficient limit cycle to waveguide
    s::Float64                              # Normalized excitation amplitude
    Ω::Float64                              # Normalized excitation frequency
end
mutable struct SolutionStruct               # Solution struct
    p::P                                    # Simulation parameters
    i::Int64                                # Simulation ID
    n_e::Int64                              # Running number of zero crossings
    event_times::Vector{Float64}            # Time stamps of the last three zero crossings
    event_states::Vector{ComplexF64}        # State at the last three zero crossings
    state::Symbol                           # Steady state: (non)oscillatory or unconverged
    record::Bool                            # Record the solution in t and a
    j::Int64                                # Solution step counter
    t::Vector{Float64}                      # Time vector for the steady state solution
    a::Vector{ComplexF64}                   # Steady state solution for the complex amp.
    a₀::ComplexF64                          # Fourier component of the complex amp. at Ω
    da::Vector{ComplexF64}                  # Time derivative of the complex amplitude
    R::ComplexF64                           # Reflection coefficient at Ω
    T::ComplexF64                           # Transmission coefficient at Ω
end

#------------------------------------ Local Functions ------------------------------------#
function computeS(path::String,f::Float64,rFFTplan::FFTW.rFFTWPlan)
    
    # Constants
    c = 345;
    ω = 2*π*f;
    k = ω/c;

    # Microphone Distances
    x₁ = 118e-3;
    x₂ = 173e-3;
    x₃ = 303e-3;

    # Define propagation matrix
    A = [exp(-1im*k*x₁) exp(1im*k*x₁);
         exp(-1im*k*x₂) exp(1im*k*x₂);
         exp(-1im*k*x₃) exp(1im*k*x₃)];
    #

    # Open data file
    data = MAT.matopen(path);
    
    # Get sampling frequency
    fs = read(data,"sampling_rate");

    # Get physical pressure (microphone signal multiplied by callibration coefficient)
    p = read(data,"mic_data")[Int64(2*fs)+1:Int64(10*fs),1:6] .* read(data,"cal_coef_mic")[1:6]';

    # Release data file
    MAT.close(data)

    # Get frequency vector
    n = size(p,1)
    f_fft = rfftfreq(n,fs);

    # Get forcing frequency index
    _, idx = findmin(abs.(f_fft .- f));
    
    # Calculate FFT of microphone signals
    sp = rFFTplan*p
    p̂ = 2/n .* @view sp[idx,:]
    
    # Calculate incident, reflected and transmitted amplitude
    (pᵣ,pᵢ) = A\p̂[1:3]
    (pₜ,p₀) = A\p̂[4:6]
    
    # Calculate reflection, transmission and back-reflection from the termination
    R = pᵣ/pᵢ
    T = pₜ/pᵢ
    C = p₀/pᵢ

    return pᵢ,T,R,C
end
function SelfOscillator!(                   # Self-oscillator equation
    da::Vector{ComplexF64},
    a::Vector{ComplexF64},
    p::SolutionStruct,
    t::Float64
    )
    @unpack μ, κ, s, Ω = p.p
    da[1] = (1im*(1-Ω^2)/(2Ω)+
        μ/2*(1-abs2(a[1]))/(1+abs2(a[1]))
        )*a[1] - 1im/(2Ω)*κ*s
end
function Resonator!(                        # Resonator equation
    da::Vector{ComplexF64},
    a::Vector{ComplexF64},
    p::SolutionStruct,
    t::Float64
    )
    @unpack μ, κ, s, Ω = p.p
    da[1] = (1im*(1-Ω^2)/(2Ω)-μ)*a[1]-
        1im/(2Ω)*κ*s
end
function PhaseZero(                         # Trigger function for unsynchronized states
    a::Vector{ComplexF64},                  #
    t::Float64,                             #
    integrator::ODEIntegrator               #
    )                                       #
    if ~integrator.p.record                 # Check if steady period has been found already
        angle(a[1])                         # Trigger when the time derivative becomes zero
    else
        1.0
    end
end
function DerivativeZero(                    # Trigger function for synchronized states
    a::Vector{ComplexF64},                  #
    t::Float64,                             #
    integrator::ODEIntegrator               #
    )                                       #
    p = integrator.p                        #
    if p.n_e<=3                             # Do not check if oscillating
        integrator.f(p.da,a,p,integrator.t) #
        norm(p.da,Inf)<1e-12                # Trigger when the time derivative nears zero
    else
        false
    end
end
function Record(                            # Trigger recording of one period
    a::Vector{ComplexF64},                  #
    t::Float64,                             #
    integrator::ODEIntegrator               #
    )                                       #
    p = integrator.p                        # Trigger only if the record flag is on and
    t = integrator.t                        # there is a required point in the current
    p.record && t >= p.t[p.j+1]             # integration step
end
function UnsynchronizedState!(              # Detect unsynchronized period (beats)
    integrator::ODEIntegrator               #
    )                                       #
    u_modified!(integrator,false)           # No jump, do not recalculate derivative
    p = integrator.p                        #
    t = integrator.t                        # Get current integration step time
    a = integrator.u[1]                     # Get current integration step state
    p.n_e += 1                              # Increment the event counter
    i_0 = mod1(p.n_e,3)                     # Get index to store current zero crossing
    p.event_times[i_0] = t                  # Store current zero crossing time
    p.event_states[i_0] = a                 # Store current zero crossing state
    if p.n_e >= 3                           # Check if two full periods are found already
        i_1 = mod1(p.n_e-1,3)               # Get index of previous stored zero crossing
        i_2 = mod1(p.n_e-2,3)               # Get index of second previous zero crossing
        current_period =                    # Calculate current period
            t - p.event_times[i_1]          #
        previous_period =                   # Calculate previous period
            p.event_times[i_1] -            #
            p.event_times[i_2]              #
        current_state =                     # Calculate current state
            a - p.event_states[i_1]         #
        previous_state =                    # Calculate previous state
            p.event_states[i_1] -           #
            p.event_states[i_2]             #
        Δ_period = abs(                     # Calculate the absolute difference between
            current_period -                # the current and the previous period
            previous_period                 # 
        )                                   #
        Δ_state = abs(                      # Calculate the absolute difference between
            current_state -                 # the current and the previous state
            previous_state                  #
        )                                   #
            
        if (Δ_period < 1e-8                 # If the difference in consequitive periods
            && Δ_state < 1e-8)              # AND the states drops below a treshold
            t1 = t+current_period           # Calculate the end of the next period
            Np = length(p.t)                # Get the number of required time points,
            dt = (t1 - t) / (Np - 1)        # calculate the uniform time step and
            @inbounds @simd for k ∈ 1:Np    # generate the time stamps for the recorded
                p.t[k] = t + (k-1) * dt     # period
            end                             #
            p.a[1] = a                      # Set initial state for the recorded period
            p.a₀ = a                        # Initiallize a running sum for the average
            p.state = :unsynchronized       # Mark the state as unsynchronized (beats)
            p.record=true                   # Mark the next period for recording
            p.j = 1                         # Initialize a counter for the recorded
        end                                 # time points
    end
end
function SynchronizedState!(                # Detect synchronized equilibria
    integrator::ODEIntegrator               #
    )                                       #
    p = integrator.p                        #
    p.state = :synchronized                 # Mark the state as synchronized
    p.a₀ = integrator.u[1]                  # Get the equilibrium state
    p.R = p.p.D11+p.p.κ̃/p.p.s*p.a₀          # Calculate the reflection coefficient
    p.T = p.p.D21+p.p.κ̃/p.p.s*p.a₀          # Calculate the transmission coefficient
    terminate!(integrator)                  # Terminate the integration for efficiency
end
function GetA!(                             # Record unsynchronized period (beats)
    integrator::ODEIntegrator               #
    )                                       #
    u_modified!(integrator,false)           # No jump, do not recalculate derivative
    p = integrator.p                        #
    t = integrator.t                        # Get current integration step time
    k=searchsortedlast(p.t,t)               # Get index of the last point within the step
    @inbounds for i ∈ p.j+1:k               # Loop through all points within the step
        p.a[i] = integrator(p.t[i],         # Get the value from the integrator via a
            Val{0};idxs=1)                  # lazy interpolation within the current step
        p.a₀ += p.a[i]                      # Increment the running sum for the average,
    end                                     # corresponding to the frequency component @Ω
    p.j = k                                 # Increment the counter for the recording
    if k==length(p.t)                       # If all required points have been filled
        p.a₀ = p.a₀ / length(p.a)           # Finalize the average (zero frequency comp.)
        p.R = p.p.D11+p.p.κ̃/p.p.s*p.a₀      # Calculate the reflection coefficient
        p.T = p.p.D21+p.p.κ̃/p.p.s*p.a₀      # Calculate the transmission coefficient
        p.record=false                      # Stop the recording
        terminate!(integrator)              # Terminate the integration for efficiency
    end
end
function GenerateSolution!(                 # Solve the family of parametrized ODEs
    Solution::Vector{SolutionStruct},       #
    Equation::ODEFunction)                  #
    u₀ = [1.0+0.0im]                        # Initial state vector
    tspan = (0.0,1e5)                       # Maximum time interval
    synchronized_cb = DiscreteCallback(     # Callback for detecting synchronized states
        DerivativeZero,                     # Trigger when the time derivative becomes zero
        SynchronizedState!,                 # Record the equilibrium state and terminate
        save_positions=(false, false)       # Do not save trigger events for efficiency
    )
    unsynchronized_cb = ContinuousCallback( # Callback for detecting unsynchronized states
        PhaseZero,                          # Trigger when phase becomes zero
        UnsynchronizedState!,nothing;       # If the period has stabilized start recording
        save_positions=(false, false)       # Do not save trigger events for efficiency
    )
    record_cb = DiscreteCallback(           # Callback for recording unsynchronized beats
        Record,                             # Trigger at equidistant times along a period
        GetA!,                              # Record the period and average, and terminate
        save_positions = (false, false)     # Do not save trigger events for efficiency
    )
    callbacks = CallbackSet(                # Callbacks for recording the steady solutions
        synchronized_cb,                    # Callback for detecting synchronized states
        unsynchronized_cb,                  # Callback for detecting unsynchronized states
        record_cb                           # Callback for recording unsynchronized beat
    )
    base_prob = ODEProblem{                 # Fundamental ODE problem without parameters
        true,                               # Declare in-place function
        FullSpecialize}(                    # Specialize for runtime
            Equation,                       # Define ODE to be solved
            u₀,                             # Define initial condition
            tspan                           # Define maximum allowed simulation time
    )
    ensemble_prob = EnsembleProblem(        # Construct for parallelized integration
        base_prob;                          # Fundamental problem to be solved
        prob_func = (prob,i,repeat) ->      # Define problem generation function by
            remake(prob;p=Solution[i]),     # filling in the parameters for each case
        output_func = (sol, i) ->           # Define how the solution is saved by
            (nothing,false),                # not saving anything for efficiency
        safetycopy = false,                 # Do not copy problems for efficiency
    )
    _ = solve(                              # Solve the ODE for different parameters
        ensemble_prob,                      # Construct for parallelized integration
        Tsit5(),                            # Integration algorithm
        EnsembleThreads();                  # Parallelization method
        trajectories = N,                   # Number of parametrized ODEs to solve
        batch_size = nthreads(),            # Number of integrations run in parallel
        callback = callbacks,               # Callback logic
        save_on=false,                      # Do not save anything for efficiency
        save_start = false,                 #
        save_everystep = false,             #
        abstol = 1e-12,                     # Tight absolute tolerance for good accuracy
        reltol = 1e-12                      # Tight relative tolerance for good accuracy
    )
end

#-----------------------------------------------------------------------------------------#
#--------------------------------- Scattering Experiment ---------------------------------#
#-----------------------------------------------------------------------------------------#

#------------------------------------ Amplitude Sweep ------------------------------------#
folder_i= "/Volumes/Alexander/SynchronizationDrivenAcoustics/Data/SideBranchConfiguration/AmplitudeSweep/20241201_";
rFFTp  = plan_rfft(zeros(Float64,400000,6),1; flags=FFTW.MEASURE);
FFTW.set_num_threads(4);
N       = 61;
M_amp_i = 53;
M_fl_i  = 51;
f_c     = 1133;
Δf      = 15;
f_vec   = LinRange(f_c-Δf,f_c+Δf,N);
a_vec_i = LinRange(1.0,2.56,M_amp_i)
fl_vec_i= LinRange(9.5,10.5,M_fl_i)

# Generate the entire map
ROOT_SBC = @__DIR__
if isfile(joinpath(ROOT_SBC,"AmplitudeSweep_i.jld"))
    println("Post-processed data exists. Loading now.")
    amp_data_i = load(joinpath(ROOT_SBC,"AmplitudeSweep_i.jld"));
    s_smap_exp_i = amp_data_i["s_smap_exp_i"];
    T_smap_exp_i = amp_data_i["T_smap_exp_i"];
    R_smap_exp_i = amp_data_i["R_smap_exp_i"];
    C_smap_exp_i = amp_data_i["C_smap_exp_i"];
else
    println("Post-processed data does not exist. Post-processing now.")
    s_smap_exp_i = zeros(ComplexF64,N,M_amp_i);
    T_smap_exp_i = zeros(ComplexF64,N,M_amp_i);
    R_smap_exp_i = zeros(ComplexF64,N,M_amp_i);
    C_smap_exp_i = zeros(ComplexF64,N,M_amp_i);
    @threads for i∈eachindex(f_vec)
        for j∈eachindex(a_vec_i)
            f = f_vec[i]
            amp = a_vec_i[j]
            flow_rate = 10.0
            path = string(folder_i,"flow=$(@sprintf("%.4f", flow_rate))_Exc=1_frq=$(@sprintf("%.2f", f))Hz_ampl=$(@sprintf("%.3f", amp))_1.mat");
            s_smap_exp_i[i,j],T_smap_exp_i[i,j],R_smap_exp_i[i,j],C_smap_exp_i[i,j] = computeS(path,f,rFFTp)
        end
    end
    save(joinpath(ROOT_SBC,"AmplitudeSweep_i.jld"),
         "s_smap_exp_i",s_smap_exp_i,
         "T_smap_exp_i",T_smap_exp_i,
         "R_smap_exp_i",R_smap_exp_i,
         "C_smap_exp_i",C_smap_exp_i
        )
end
# Separate two representative amplitudes
# First one including the invisibility point
amp_high_i = 2.5;
s_high_s_exp_i = s_smap_exp_i[:,findall(a_vec_i.≈amp_high_i)[1]];
T_high_s_exp_i = T_smap_exp_i[:,findall(a_vec_i.≈amp_high_i)[1]];
R_high_s_exp_i = R_smap_exp_i[:,findall(a_vec_i.≈amp_high_i)[1]];
C_high_s_exp_i = C_smap_exp_i[:,findall(a_vec_i.≈amp_high_i)[1]];
# The second one being superradiant
amp_low_i = 2.14;
s_low_s_exp_i = s_smap_exp_i[:,findall(a_vec_i.≈amp_low_i)[1]];
T_low_s_exp_i = T_smap_exp_i[:,findall(a_vec_i.≈amp_low_i)[1]];
R_low_s_exp_i = R_smap_exp_i[:,findall(a_vec_i.≈amp_low_i)[1]];
C_low_s_exp_i = C_smap_exp_i[:,findall(a_vec_i.≈amp_low_i)[1]];

#--------------------------------------- Flow Sweep --------------------------------------#
folder_i = "/Volumes/Alexander/SynchronizationDrivenAcoustics/SideBranchConfiguration/FlowSweep/20241201_";
# Generate the entire map
if isfile(joinpath(ROOT_SBC,"FlowSweep_i.jld"))
    println("Post-processed data exists. Loading now.")
    flow_data_i = load(joinpath(ROOT_SBC,"FlowSweep_i.jld"));
    s_flmap_exp_i = flow_data_i["s_flmap_exp_i"];
    T_flmap_exp_i = flow_data_i["T_flmap_exp_i"];
    R_flmap_exp_i = flow_data_i["R_flmap_exp_i"];
    C_flmap_exp_i = flow_data_i["C_flmap_exp_i"];
else
    println("Post-processed data does not exist. Post-processing now.")
    s_flmap_exp_i = zeros(ComplexF64,N,M_fl_i);
    T_flmap_exp_i = zeros(ComplexF64,N,M_fl_i);
    R_flmap_exp_i = zeros(ComplexF64,N,M_fl_i);
    C_flmap_exp_i = zeros(ComplexF64,N,M_fl_i);
    @threads for i∈eachindex(f_vec)
        for j∈eachindex(fl_vec_i)
            f = f_vec[i]
            amp = 2.5
            flow_rate = fl_vec_i[j]
            path = string(folder_i,"flow=$(@sprintf("%.4f", flow_rate))_Exc=1_frq=$(@sprintf("%.2f", f))Hz_ampl=$(@sprintf("%.3f", amp))_1.mat");
            s_flmap_exp_i[i,j],T_flmap_exp_i[i,j],R_flmap_exp_i[i,j],C_flmap_exp_i[i,j] = computeS(path,f,rFFTp)
        end
    end
    save(joinpath(ROOT_SBC,"FlowSweep_i.jld"),
         "s_flmap_exp_i",s_flmap_exp_i,
         "T_flmap_exp_i",T_flmap_exp_i,
         "R_flmap_exp_i",R_flmap_exp_i,
         "C_flmap_exp_i",C_flmap_exp_i
        )
end
# Separate two representative flow rates
# First one below the invisibility point
flow_rate_low_i = 9.88;
s_low_fl_exp_i = s_flmap_exp_i[:,findall(fl_vec_i.≈flow_rate_low_i)[1]];
T_low_fl_exp_i = T_flmap_exp_i[:,findall(fl_vec_i.≈flow_rate_low_i)[1]];
R_low_fl_exp_i = R_flmap_exp_i[:,findall(fl_vec_i.≈flow_rate_low_i)[1]];
C_low_fl_exp_i = C_flmap_exp_i[:,findall(fl_vec_i.≈flow_rate_low_i)[1]];
# The second one above the invisibility point
flow_rate_high_i = 9.94;
s_high_fl_exp_i = s_flmap_exp_i[:,findall(fl_vec_i.≈flow_rate_high_i)[1]];
T_high_fl_exp_i = T_flmap_exp_i[:,findall(fl_vec_i.≈flow_rate_high_i)[1]];
R_high_fl_exp_i = R_flmap_exp_i[:,findall(fl_vec_i.≈flow_rate_high_i)[1]];
C_high_fl_exp_i = C_flmap_exp_i[:,findall(fl_vec_i.≈flow_rate_high_i)[1]];

#--------------------------------------- Zero Flow ---------------------------------------#
folder_i = "/Volumes/Alexander/SynchronizationDrivenAcoustics/SideBranchConfiguration/NoFlow/20241201_";
if isfile(joinpath(ROOT_SBC,"NoFlow_i.jld"))
    println("Post-processed data exists. Loading now.")
    noflow_data_i = load(joinpath(ROOT_SBC,"NoFlow_i.jld"));
    s_noflow_exp_i = noflow_data_i["s_noflow_exp_i"];
    T_noflow_exp_i = noflow_data_i["T_noflow_exp_i"];
    R_noflow_exp_i = noflow_data_i["R_noflow_exp_i"];
    C_noflow_exp_i = noflow_data_i["C_noflow_exp_i"];
else
    println("Post-processed data does not exist. Post-processing now.")
    s_noflow_exp_i = zeros(ComplexF64,length(f_vec));
    T_noflow_exp_i = zeros(ComplexF64,length(f_vec));
    R_noflow_exp_i = zeros(ComplexF64,length(f_vec));
    C_noflow_exp_i = zeros(ComplexF64,length(f_vec));
    @threads for i∈eachindex(f_vec)
        f = f_vec[i]
        amp = 2.5
        path = string(folder_i,"flow=0.0000_Exc=1_frq=$(@sprintf("%.2f", f))Hz_ampl=$(@sprintf("%.3f", amp))_1.mat");
        s_noflow_exp_i[i],T_noflow_exp_i[i],R_noflow_exp_i[i],C_noflow_exp_i[i] = computeS(path,f,rFFTp)
    end
    save(joinpath(ROOT_SBC,"NoFlow_i.jld"),
         "s_noflow_exp_i",s_noflow_exp_i,
         "T_noflow_exp_i",T_noflow_exp_i,
         "R_noflow_exp_i",R_noflow_exp_i,
         "C_noflow_exp_i",C_noflow_exp_i)
end

#-----------------------------------------------------------------------------------------#
#--------------------------------- Scattering Simulation ---------------------------------#
#-----------------------------------------------------------------------------------------#

#----------------------------------- System Parameters -----------------------------------#
D11_i = 0.05*exp(-1.362im)                    # Reflection direct pathway
D21_i = 0.965*exp(0.757im)                 # Transmission direct pathway
p₀_i  = 270                                 # Unperturbed limit cycle pressure (Pa)
f₀_i  = 1132.314                            # Unperturbed limit cycle frequency (Hz)
μ_i   = 0.1                                 # Nonlinearity coefficient
κ_i   = 0.383                               # Coupling coefficient waveguide to limit cycle
κ̃_i   = 0.0253                              # Coupling coefficient limit cycle to waveguide

#--------------------------------- Simulation Parameters ---------------------------------#
Solution_i = Vector{SolutionStruct}(undef, N) # Temporary array of solution structs
SO_ODE = ODEFunction{true,FullSpecialize}(SelfOscillator!)
Resonator_ODE = ODEFunction{true,FullSpecialize}(Resonator!)

#------------------------------------ Amplitude Sweep ------------------------------------#

#............................... High excitation amplitude ...............................#
@threads for i ∈ 1:N                        # Initialize the solution structs

    s_i = abs.(s_high_s_exp_i[i])/p₀_i      # Calculate the normalized excitation amplitude
    Ω_i = f_vec[i]/f₀_i                     # Calculate the normalized excitation frequency

    Solution_i[i] = SolutionStruct(         # Generate the i-th parameter struct
        P(                                  # Simulation parameters
            D11_i,                          # Reflection direct pathway
            D21_i,                          # Transmission direct pathway
            μ_i,                            # Nonlinearity coefficient
            κ_i,                            # Coupling coefficient waveguide to limit cycle
            κ̃_i,                            # Coupling coefficient limit cycle to waveguide
            s_i,                            # Normalized excitation amplitude
            Ω_i                             # Normalized excitation frequency
        ),                                  #
        i,                                  # Simulation ID
        0,                                  # Running number of zero crossings
        zeros(Float64,3),                   # Time stamps of the last five zero crossings
        zeros(ComplexF64,3),                # State at the last five zero crossings
        :unconverged,                       # Steady state; (un)synchronized or unconverged
        false,                              # Record the following period in t and a
        0,                                  # Solution step counter
        zeros(Float64,1024),                # Time vector for the steady state solution, t
        zeros(ComplexF64,1024),             # Steady state solution for the complex amp, a
        0.0im,                              # Fourier component of the complex amp. at Ω
        zeros(ComplexF64,1,),               # Time derivative of the complex amplitude
        0.0im,                              # Reflection coefficient at Ω
        0.0im,                              # Transmission coefficient at Ω
    )
end

GenerateSolution!(Solution_i,SO_ODE)        # Solve the ODE for different parameters
Solution_high_s_thy_i = StructArray(        # Save the results (makes a copy)
    Solution_i
)

T_high_s_thy_i = Solution_high_s_thy_i.T    # Get transmission vector for plotting
R_high_s_thy_i = Solution_high_s_thy_i.R    # Get reflection vector for plotting

#................................ Low excitation amplitude ...............................#
@threads for i ∈ 1:N                        # Fill the vector of parameter tuples

    s_i = abs.(s_low_s_exp_i[i])/p₀_i       # Calculate the normalized excitation amplitude
    Ω_i = f_vec[i]/f₀_i                     # Calculate the normalized excitation frequency

    Solution_i[i].p = P(                    # Generate the i-th tuple
        D11_i,                              # Reflection direct pathway
        D21_i,                              # Transmission direct pathway
        μ_i,                                # Nonlinearity coefficient
        κ_i,                                # Coupling coefficient waveguide to limit cycle
        κ̃_i,                                # Coupling coefficient limit cycle to waveguide
        s_i,                                # Normalized excitation amplitude
        Ω_i                                 # Normalized excitation frequency
    )
    Solution_i[i].n_e = 0                   # Reset callback counter
    Solution_i[i].state = :unconverged      # Reset state to :unconverged
    Solution_i[i].t .= 0                    # Reset time vector
    Solution_i[i].a .= 0                    # Reset state vector
end

GenerateSolution!(Solution_i,SO_ODE)        # Solve the ODE for different parameters
Solution_low_s_thy_i = StructArray(         # Save the results (makes a copy)
    Solution_i
)

T_low_s_thy_i = Solution_low_s_thy_i.T      # Get transmission vector for plotting
R_low_s_thy_i = Solution_low_s_thy_i.R      # Get reflection vector for plotting

#--------------------------------------- Flow Sweep --------------------------------------#

#.................................... High volume flow ...................................#
@threads for i ∈ 1:N                        # Fill the vector of parameter tuples

    s_i = abs.(s_high_fl_exp_i[i])/p₀_i     # Calculate the normalized excitation amplitude
    Ω_i = f_vec[i]/(f₀_i+0.7)               # Calculate the normalized excitation frequency

    Solution_i[i].p = P(                    # Generate the i-th tuple
        D11_i,                              # Reflection direct pathway
        D21_i,                              # Transmission direct pathway
        μ_i,                                # Nonlinearity coefficient
        κ_i,                                # Coupling coefficient waveguide to limit cycle
        κ̃_i,                                # Coupling coefficient limit cycle to waveguide
        s_i,                                # Normalized excitation amplitude
        Ω_i                                 # Normalized excitation frequency
    )
    Solution_i[i].n_e = 0                   # Reset callback counter
    Solution_i[i].state = :unconverged      # Reset state to :unconverged
    Solution_i[i].t .= 0                    # Reset time vector
    Solution_i[i].a .= 0                    # Reset state vector
end

GenerateSolution!(Solution_i,SO_ODE)        # Solve the ODE for different parameters
Solution_high_fl_thy_i = StructArray(       # Save the results (makes a copy)
    Solution_i
)

T_high_fl_thy_i = Solution_high_fl_thy_i.T  # Get transmission vector for plotting
R_high_fl_thy_i = Solution_high_fl_thy_i.R  # Get reflection vector for plotting

#.................................... Low volume flow ....................................#
@threads for i ∈ 1:N                        # Fill the vector of parameter tuples

    s_i = abs.(s_low_fl_exp_i[i])/p₀_i      # Calculate the normalized excitation amplitude
    Ω_i = f_vec[i]/(f₀_i-1.1)               # Calculate the normalized excitation frequency

    Solution_i[i].p = P(                    # Generate the i-th tuple
        D11_i,                              # Reflection direct pathway
        D21_i,                              # Transmission direct pathway
        μ_i,                                # Nonlinearity coefficient
        κ_i,                                # Coupling coefficient waveguide to limit cycle
        κ̃_i,                                # Coupling coefficient limit cycle to waveguide
        s_i,                                # Normalized excitation amplitude
        Ω_i                                 # Normalized excitation frequency
    )
    Solution_i[i].n_e = 0                   # Reset callback counter
    Solution_i[i].state = :unconverged      # Reset state to :unconverged
    Solution_i[i].t .= 0                    # Reset time vector
    Solution_i[i].a .= 0                    # Reset state vector
end

GenerateSolution!(Solution_i,SO_ODE)        # Solve the ODE for different parameters
Solution_low_fl_thy_i = StructArray(        # Save the results (makes a copy)
    Solution_i
)

T_low_fl_thy_i = Solution_low_fl_thy_i.T    # Get transmission vector for plotting
R_low_fl_thy_i = Solution_low_fl_thy_i.R    # Get reflection vector for plotting

#--------------------------------------- Zero Flow ---------------------------------------#
@threads for i ∈ 1:N                        # Fill the vector of parameter tuples

    s_i = abs.(s_noflow_exp_i[i])/p₀_i      # Calculate the normalized excitation amplitude
    Ω_i = f_vec[i]/f₀_i                     # Calculate the normalized excitation frequency

    Solution_i[i].p = P(                    # Generate the i-th tuple
        D11_i,                              # Reflection direct pathway
        D21_i,                              # Transmission direct pathway
        μ_i,                                # Nonlinearity coefficient
        κ_i,                                # Coupling coefficient waveguide to limit cycle
        κ̃_i,                                # Coupling coefficient limit cycle to waveguide
        s_i,                                # Normalized excitation amplitude
        Ω_i                                 # Normalized excitation frequency
    )
    Solution_i[i].n_e = 0                   # Reset callback counter
    Solution_i[i].state = :unconverged      # Reset state to :unconverged
    Solution_i[i].t .= 0                    # Reset time vector
    Solution_i[i].a .= 0                    # Reset state vector
end

GenerateSolution!(Solution_i,Resonator_ODE) # Solve the ODE for different parameters
Solution_noflow_thy_i = StructArray(        # Save the results (makes a copy)
    Solution_i
)

T_noflow_thy_i = Solution_noflow_thy_i.T    # Get transmission vector for plotting
R_noflow_thy_i = Solution_noflow_thy_i.R    # Get reflection vector for plotting
side_branch_configuration_run = true
