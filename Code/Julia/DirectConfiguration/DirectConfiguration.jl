#-----------------------------------------------------------------------------------------#
#---------------------------------- Direct Configuration ---------------------------------#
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
function ComputeSpectrum(path::String,f::Float64,rFFTplan::FFTW.rFFTWPlan)
    # Open data file
    data = MAT.matopen(path);
    
    # Get sampling frequency
    fs = read(data,"sampling_rate");

    # Get physical pressure (microphone signal multiplied by callibration coefficient)
    p = read(data,"mic_data")[Int64(2*fs)+1:Int64(10*fs),7] .* read(data,"cal_coef_mic")[7];

    # Release data file
    MAT.close(data)
    
    # Get frequency vector
    n = length(p)
    f_fft = rfftfreq(n,fs);

    # Get cutoff frequency index
    _, idx = findmin(abs.(f_fft .- f))
    
    # Calculate FFT of inside microphone signal
    sp = rFFTplan*p
    p̂ = (2/n) .* sp

    return f_fft[2:idx], p̂[2:idx]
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
folder = "/Volumes/Alexander/SynchronizationDrivenAcoustics/Data/DirectConfiguration/AmplitudeSweep/20241126_";
rFFTp  = plan_rfft(zeros(Float64,400000,6),1; flags=FFTW.MEASURE);
FFTW.set_num_threads(4);
N      = 61;
M_amp  = 76;
M_fl   = 51;
f_c    = 1133;
Δf     = 15;
f_vec  = LinRange(f_c-Δf,f_c+Δf,N);
a_vec  = LinRange(0.5,2.0,M_amp)
fl_vec = LinRange(8.5,9.5,M_fl)

# Generate the entire map
ROOT_DC = @__DIR__
if isfile(joinpath(ROOT_DC,"AmplitudeSweep.jld"))
    println("Post-processed data exists. Loading now.")
    amp_data = load(joinpath(ROOT_DC,"AmplitudeSweep.jld"));
    s_smap_exp = amp_data["s_smap_exp"];
    T_smap_exp = amp_data["T_smap_exp"];
    R_smap_exp = amp_data["R_smap_exp"];
    C_smap_exp = amp_data["C_smap_exp"];
else
    println("Post-processed data does not exist. Post-processing now.")
    s_smap_exp = zeros(ComplexF64,N,M_amp);
    T_smap_exp = zeros(ComplexF64,N,M_amp);
    R_smap_exp = zeros(ComplexF64,N,M_amp);
    C_smap_exp = zeros(ComplexF64,N,M_amp);
    @threads for i∈eachindex(f_vec)
        for j∈eachindex(a_vec)
            f = f_vec[i]
            amp = a_vec[j]
            flow_rate = 9.0
            path = string(folder,"flow=$(@sprintf("%.4f", flow_rate))_Exc=1_frq=$(@sprintf("%.2f", f))Hz_ampl=$(@sprintf("%.3f", amp))_1.mat");
            s_smap_exp[i,j],T_smap_exp[i,j],R_smap_exp[i,j],C_smap_exp[i,j] = computeS(path,f,rFFTp)
        end
    end
    save(joinpath(ROOT_DC,"AmplitudeSweep.jld"),
        "s_smap_exp",s_smap_exp,
        "T_smap_exp",T_smap_exp,
        "R_smap_exp",R_smap_exp,
        "C_smap_exp",C_smap_exp
    )
end
# Separate two representative amplitudes
# First one including the invisibility point
amp_high = 1.56;
s_high_s_exp = s_smap_exp[:,findall(a_vec.≈amp_high)[1]];
T_high_s_exp = T_smap_exp[:,findall(a_vec.≈amp_high)[1]];
R_high_s_exp = R_smap_exp[:,findall(a_vec.≈amp_high)[1]];
C_high_s_exp = C_smap_exp[:,findall(a_vec.≈amp_high)[1]];
# The second one being superradiant
amp_low = 1.26;
s_low_s_exp = s_smap_exp[:,findall(a_vec.≈amp_low)[1]];
T_low_s_exp = T_smap_exp[:,findall(a_vec.≈amp_low)[1]];
R_low_s_exp = R_smap_exp[:,findall(a_vec.≈amp_low)[1]];
C_low_s_exp = C_smap_exp[:,findall(a_vec.≈amp_low)[1]];

#--------------------------------------- Flow Sweep --------------------------------------#
folder = "/Volumes/Alexander/SynchronizationDrivenAcoustics/DirectConfiguration/FlowSweep/20241126_";
# Generate the entire map
if isfile(joinpath(ROOT_DC,"FlowSweep.jld"))
    println("Post-processed data exists. Loading now.")
    flow_data = load(joinpath(ROOT_DC,"FlowSweep.jld"));
    s_flmap_exp = flow_data["s_flmap_exp"];
    T_flmap_exp = flow_data["T_flmap_exp"];
    R_flmap_exp = flow_data["R_flmap_exp"];
    C_flmap_exp = flow_data["C_flmap_exp"];
else
    println("Post-processed data does not exist. Post-processing now.")
    s_flmap_exp = zeros(ComplexF64,N,M_fl);
    T_flmap_exp = zeros(ComplexF64,N,M_fl);
    R_flmap_exp = zeros(ComplexF64,N,M_fl);
    C_flmap_exp = zeros(ComplexF64,N,M_fl);
    @threads for i∈eachindex(f_vec)
        for j∈eachindex(fl_vec)
            f = f_vec[i]
            amp = 1.56
            flow_rate = fl_vec[j]
            path = string(folder,"flow=$(@sprintf("%.4f", flow_rate))_Exc=1_frq=$(@sprintf("%.2f", f))Hz_ampl=$(@sprintf("%.3f", amp))_1.mat");
            s_flmap_exp[i,j],T_flmap_exp[i,j],R_flmap_exp[i,j],C_flmap_exp[i,j] = computeS(path,f,rFFTp)
        end
    end
    save(joinpath(ROOT_DC,"FlowSweep.jld"),
        "s_flmap_exp",s_flmap_exp,
        "T_flmap_exp",T_flmap_exp,
        "R_flmap_exp",R_flmap_exp,
        "C_flmap_exp",C_flmap_exp
    )
end
# Separate two representative flow rates
# First one below the invisibility point
flow_rate_low = 8.94;
s_low_fl_exp = s_flmap_exp[:,findall(fl_vec.≈flow_rate_low)[1]];
T_low_fl_exp = T_flmap_exp[:,findall(fl_vec.≈flow_rate_low)[1]];
R_low_fl_exp = R_flmap_exp[:,findall(fl_vec.≈flow_rate_low)[1]];
C_low_fl_exp = C_flmap_exp[:,findall(fl_vec.≈flow_rate_low)[1]];
# The second one above the invisibility point
flow_rate_high = 9.02;
s_high_fl_exp = s_flmap_exp[:,findall(fl_vec.≈flow_rate_high)[1]];
T_high_fl_exp = T_flmap_exp[:,findall(fl_vec.≈flow_rate_high)[1]];
R_high_fl_exp = R_flmap_exp[:,findall(fl_vec.≈flow_rate_high)[1]];
C_high_fl_exp = C_flmap_exp[:,findall(fl_vec.≈flow_rate_high)[1]];

#--------------------------------------- Zero Flow ---------------------------------------#
folder = "/Volumes/Alexander/SynchronizationDrivenAcoustics/DirectConfiguration/NoFlow/20241126_";
if isfile(joinpath(ROOT_DC,"NoFlow.jld"))
    println("Post-processed data exists. Loading now.")
    noflow_data = load(joinpath(ROOT_DC,"NoFlow.jld"));
    s_noflow_exp = noflow_data["s_noflow_exp"];
    T_noflow_exp = noflow_data["T_noflow_exp"];
    R_noflow_exp = noflow_data["R_noflow_exp"];
    C_noflow_exp = noflow_data["C_noflow_exp"];
else
    println("Post-processed data does not exist. Post-processing now.")
    s_noflow_exp = zeros(ComplexF64,length(f_vec));
    T_noflow_exp = zeros(ComplexF64,length(f_vec));
    R_noflow_exp = zeros(ComplexF64,length(f_vec));
    C_noflow_exp = zeros(ComplexF64,length(f_vec));
    @threads for i∈eachindex(f_vec)
        f = f_vec[i]
        amp = 1.56
        path = string(folder,"flow=0.0000_Exc=1_frq=$(@sprintf("%.2f", f))Hz_ampl=$(@sprintf("%.3f", amp))_1.mat");
        s_noflow_exp[i],T_noflow_exp[i],R_noflow_exp[i],C_noflow_exp[i] = computeS(path,f,rFFTp)
    end
    save(joinpath(ROOT_DC,"NoFlow.jld"),
        "s_noflow_exp",s_noflow_exp,
        "T_noflow_exp",T_noflow_exp,
        "R_noflow_exp",R_noflow_exp,
        "C_noflow_exp",C_noflow_exp
    )
end

#---------------------------------- Frequency Spectrum -----------------------------------#
folder = "/Volumes/Alexander/SynchronizationDrivenAcoustics/DirectConfiguration/AmplitudeSweep/20241126_";
rFFTp  = plan_rfft(zeros(Float64,400000),1; flags=FFTW.MEASURE);
f_cutoff = 5000;
if isfile(joinpath(ROOT_DC,"Spectrum.jld"))
    println("Post-processed data exists. Loading now.")
    sp_data = load(joinpath(ROOT_DC,"Spectrum.jld"));
    f_sp_exp = sp_data["f_sp_exp"];
    sp_frmap_exp = sp_data["sp_frmap_exp"];
else
    println("Post-processed data does not exist. Post-processing now.")
    f_sp_exp = zeros(Float64,Int64(f_cutoff/(1/8)),);
    sp_frmap_exp = zeros(ComplexF64,Int64(f_cutoff/(1/8)),N);
    @threads for i∈eachindex(f_vec)
        f = f_vec[i]
        amp = amp_high
        flow_rate = 9.0
        path = string(folder,"flow=$(@sprintf("%.4f", flow_rate))_Exc=1_frq=$(@sprintf("%.2f", f))Hz_ampl=$(@sprintf("%.3f", amp))_1.mat");
        if i==1
            #
            f_sp_exp[:], sp_frmap_exp[:,i] = ComputeSpectrum(path,f_cutoff,rFFTp)
        else
            _, sp_frmap_exp[:,i] = ComputeSpectrum(path,f_cutoff,rFFTp)
        end
    end
    save(joinpath(ROOT_DC,"Spectrum.jld"),
        "f_sp_exp",f_sp_exp,
        "sp_frmap_exp",sp_frmap_exp
    )
end

#-----------------------------------------------------------------------------------------#
#--------------------------------- Scattering Simulation ---------------------------------#
#-----------------------------------------------------------------------------------------#

#----------------------------------- System Parameters -----------------------------------#
D11 = 0.935*exp(0.676im)                   # Reflection direct pathway
D21 = 0.07*exp(-2.066im)                     # Transmission direct pathway
p₀  = 185                                   # Unperturbed limit cycle pressure (Pa)
f₀  = 1132.176                              # Unperturbed limit cycle frequency (Hz)
μ   = 0.233                                 # Nonlinearity coefficient
κ   = 0.389                                 # Coupling coefficient waveguide to limit cycle
κ̃   = 0.027                                 # Coupling coefficient limit cycle to waveguide

#--------------------------------- Simulation Parameters ---------------------------------#
Solution = Vector{SolutionStruct}(undef, N) # Temporary array of solution structs
SO_ODE = ODEFunction{true,FullSpecialize}(SelfOscillator!)
Resonator_ODE = ODEFunction{true,FullSpecialize}(Resonator!)

#------------------------------------ Amplitude Sweep ------------------------------------#

#............................... High excitation amplitude ...............................#
@threads for i ∈ 1:N                        # Initialize the solution structs

    s = abs.(s_high_s_exp[i])/p₀            # Calculate the normalized excitation amplitude
    Ω = f_vec[i]/f₀                         # Calculate the normalized excitation frequency

    Solution[i] = SolutionStruct(           # Generate the i-th parameter struct
        P(                                  # Simulation parameters
            D11,                            # Reflection direct pathway
            D21,                            # Transmission direct pathway
            μ,                              # Nonlinearity coefficient
            κ,                              # Coupling coefficient waveguide to limit cycle
            κ̃,                              # Coupling coefficient limit cycle to waveguide
            s,                              # Normalized excitation amplitude
            Ω                               # Normalized excitation frequency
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

GenerateSolution!(Solution,SO_ODE)          # Solve the ODE for different parameters
Solution_high_s_thy = StructArray(Solution) # Save the results (makes a copy)

T_high_s_thy = Solution_high_s_thy.T        # Get transmission vector for plotting
R_high_s_thy = Solution_high_s_thy.R        # Get reflection vector for plotting

#................................ Low excitation amplitude ...............................#
@threads for i ∈ 1:N                        # Fill the vector of parameter tuples

    s = abs.(s_low_s_exp[i])/p₀             # Calculate the normalized excitation amplitude
    Ω = f_vec[i]/f₀                         # Calculate the normalized excitation frequency

    Solution[i].p = P(                      # Generate the i-th tuple
        D11,                                # Reflection direct pathway
        D21,                                # Transmission direct pathway
        μ,                                  # Nonlinearity coefficient
        κ,                                  # Coupling coefficient waveguide to limit cycle
        κ̃,                                  # Coupling coefficient limit cycle to waveguide
        s,                                  # Normalized excitation amplitude
        Ω                                   # Normalized excitation frequency
    )
    Solution[i].n_e = 0                     # Reset callback counter
    Solution[i].state = :unconverged        # Reset state to :unconverged
    Solution[i].t .= 0                      # Reset time vector
    Solution[i].a .= 0                      # Reset state vector
end

GenerateSolution!(Solution,SO_ODE)          # Solve the ODE for different parameters
Solution_low_s_thy = StructArray(Solution)  # Save the results (makes a copy)

T_low_s_thy = Solution_low_s_thy.T          # Get transmission vector for plotting
R_low_s_thy = Solution_low_s_thy.R          # Get reflection vector for plotting

#--------------------------------------- Flow Sweep --------------------------------------#

#.................................... High volume flow ...................................#
@threads for i ∈ 1:N                        # Fill the vector of parameter tuples

    s = abs.(s_high_fl_exp[i])/p₀           # Calculate the normalized excitation amplitude
    Ω = f_vec[i]/(f₀+1.1)                   # Calculate the normalized excitation frequency

    Solution[i].p = P(                      # Generate the i-th tuple
        D11,                                # Reflection direct pathway
        D21,                                # Transmission direct pathway
        μ,                                  # Nonlinearity coefficient
        κ,                                  # Coupling coefficient waveguide to limit cycle
        κ̃,                                  # Coupling coefficient limit cycle to waveguide
        s,                                  # Normalized excitation amplitude
        Ω                                   # Normalized excitation frequency
    )
    Solution[i].n_e = 0                     # Reset callback counter
    Solution[i].state = :unconverged        # Reset state to :unconverged
    Solution[i].t .= 0                      # Reset time vector
    Solution[i].a .= 0                      # Reset state vector
end

GenerateSolution!(Solution,SO_ODE)          # Solve the ODE for different parameters
Solution_high_fl_thy = StructArray(Solution)# Save the results (makes a copy)

T_high_fl_thy = Solution_high_fl_thy.T      # Get transmission vector for plotting
R_high_fl_thy = Solution_high_fl_thy.R      # Get reflection vector for plotting

#.................................... Low volume flow ....................................#
@threads for i ∈ 1:N                        # Fill the vector of parameter tuples

    s = abs.(s_low_fl_exp[i])/p₀            # Calculate the normalized excitation amplitude
    Ω = f_vec[i]/(f₀-1.0)                   # Calculate the normalized excitation frequency

    Solution[i].p = P(                      # Generate the i-th tuple
        D11,                                # Reflection direct pathway
        D21,                                # Transmission direct pathway
        μ,                                  # Nonlinearity coefficient
        κ,                                  # Coupling coefficient waveguide to limit cycle
        κ̃,                                  # Coupling coefficient limit cycle to waveguide
        s,                                  # Normalized excitation amplitude
        Ω                                   # Normalized excitation frequency
    )
    Solution[i].n_e = 0                     # Reset callback counter
    Solution[i].state = :unconverged        # Reset state to :unconverged
    Solution[i].t .= 0                      # Reset time vector
    Solution[i].a .= 0                      # Reset state vector
end

GenerateSolution!(Solution,SO_ODE)          # Solve the ODE for different parameters
Solution_low_fl_thy = StructArray(Solution) # Save the results (makes a copy)

T_low_fl_thy = Solution_low_fl_thy.T        # Get transmission vector for plotting
R_low_fl_thy = Solution_low_fl_thy.R        # Get reflection vector for plotting

#--------------------------------------- Zero Flow ---------------------------------------#
@threads for i ∈ 1:N                        # Fill the vector of parameter tuples

    s = abs.(s_noflow_exp[i])/p₀            # Calculate the normalized excitation amplitude
    Ω = f_vec[i]/f₀                         # Calculate the normalized excitation frequency

    Solution[i].p = P(                      # Generate the i-th tuple
        D11,                                # Reflection direct pathway
        D21,                                # Transmission direct pathway
        μ,                                  # Nonlinearity coefficient
        κ,                                  # Coupling coefficient waveguide to limit cycle
        κ̃,                                  # Coupling coefficient limit cycle to waveguide
        s,                                  # Normalized excitation amplitude
        Ω                                   # Normalized excitation frequency
    )
    Solution[i].n_e = 0                     # Reset callback counter
    Solution[i].state = :unconverged        # Reset state to :unconverged
    Solution[i].t .= 0                      # Reset time vector
    Solution[i].a .= 0                      # Reset state vector
end

GenerateSolution!(Solution,Resonator_ODE)   # Solve the ODE for different parameters
Solution_noflow_thy = StructArray(Solution) # Save the results (makes a copy)

T_noflow_thy = Solution_noflow_thy.T        # Get transmission vector for plotting
R_noflow_thy = Solution_noflow_thy.R        # Get reflection vector for plotting
direct_configuration_run = true
