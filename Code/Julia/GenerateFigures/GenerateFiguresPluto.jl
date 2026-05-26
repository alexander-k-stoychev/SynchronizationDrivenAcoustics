### A Pluto.jl notebook ###
# v0.20.21

using Markdown
using InteractiveUtils

# ╔═╡ 9ec6e938-34d1-11f1-1733-07e3aa9988d7
#---------------------------------- Load Packages ----------------------------------#
begin
	using LinearAlgebra
	using Printf
	using GLMakie
	using CairoMakie
	using GeometryTypes
	using FileIO
	using LaTeXStrings
	import Pkg
	Pkg.add("OrdinaryDiffEqCore")
end

# ╔═╡ 5145cf4c-35b2-467e-8128-a35ed5f2b6ab
#------------------------------------ Load Data ------------------------------------#
begin
	ROOT_PROJECT = dirname(dirname(dirname(@__DIR__)))
	if ~(@isdefined direct_configuration_run)
	    include(joinpath(ROOT_PROJECT,"Code/Julia/DirectConfiguration/DirectConfiguration.jl"))
	end
	
	if ~(@isdefined side_branch_configuration_run)
	    include(joinpath(ROOT_PROJECT,"Code/Julia/SideBranchConfiguration/SideBranchConfiguration.jl"))
	end
end;

# ╔═╡ 859f5806-6a8a-4580-b3ac-9a1ad6e940a9
md"# Load Packages"

# ╔═╡ fe40716f-691d-46c6-9c29-ad6fb75ae8a1
md"# Define Plotting Functions"

# ╔═╡ 05315f3e-cd3f-48e6-a7f7-528cc61fe00d
#--------------------------------- Local Functions --------------------------------#
begin
	function plot_sketch()
	    arrowsize = 6
	    arrowcolor = :black
	    fontsize = 10
	    lw1 = 1
	    lw2 = 0.75
	
	    set_theme!(
	        theme_latexfonts(),
	        fontsize = fontsize,
	        Axis = (
	            leftspinevisible   = false,
	            rightspinevisible  = false,
	            topspinevisible    = false,
	            bottomspinevisible = false,
	            width = 110,
	            height = 30,
	        ),
	    )
	
	    rightcarvedarrow = Makie.Polygon(Point2f[(0, 0), (-1, 0.25), (-0.75, 0), (-1, -0.25)])
	    upcarvedarrow = Makie.Polygon(Point2f[(0, 0), (0.25, -1), (0, -0.75), (-0.25, -1)])
	
	    fig = Figure(size = (246,100))
	
	    ax1 = Axis(fig[1, 1])
	    hidedecorations!(ax1)
	    ax2 = Axis(fig[2, 1])
	    hidedecorations!(ax2)
	    ax3 = Axis(fig[3, 1])
	    hidedecorations!(ax3)
	
	    ax4 = Axis(fig[1, 2],width=20,height=30,limits = (nothing, nothing),
	        aspect = DataAspect(),yreversed = true)
	    hidedecorations!(ax4)
	    ax5 = Axis(fig[2, 2],width=25,height=30,limits = (nothing, nothing),
	        aspect = DataAspect(),yreversed = true)
	    hidedecorations!(ax5)
	    ax6 = Axis(fig[3, 2],width=18,height=30,limits = (nothing, nothing),
	        aspect = DataAspect(),yreversed = true)
	    hidedecorations!(ax6)
	
	    ax7 = Axis(fig[1, 3])
	    hidedecorations!(ax7)
	    ax8 = Axis(fig[2, 3])
	    hidedecorations!(ax8)
	    # ax9 = Axis(fig[3, 3])
	    # hidedecorations!(ax9)
	
	    Makie.rowgap!(fig.layout,5)
	    Makie.colgap!(fig.layout,5)
	
	    # Axis 1
	    Makie.lines!(ax1,-pi..3.5, x -> 0,color = arrowcolor,linewidth=lw2)
	    Makie.scatter!(ax1, 3.7, 0,
	        marker=rightcarvedarrow, markersize=arrowsize, color=arrowcolor)
	    Makie.lines!(ax1,[0;0], [-1;1.5],color = arrowcolor,linewidth=lw2)
	    Makie.scatter!(ax1, 0, 1.7,
	        marker=upcarvedarrow, markersize=arrowsize, color=arrowcolor)
	    Makie.lines!(ax1, -pi..0, x -> sin(20*x),
	        color = Makie.RGB(0.8,0.0,0.0),linewidth=lw2)
	    Makie.lines!(ax1, 0..pi, x -> exp(-2*x)*sin(20*x),
	        color = Makie.RGB(0.8,0.0,0.0),linewidth=lw2)
	    Makie.lines!(ax1, -pi..0, x -> 1,
	        color = Makie.RGB(0.8,0.0,0.0),linewidth=lw1)
	    Makie.lines!(ax1, 0..pi, x -> exp(-2*x),
	        color = Makie.RGB(0.8,0.0,0.0),linewidth=lw1)
	    Makie.lines!(ax1, -pi..0, x -> -1,
	        color = Makie.RGB(0.8,0.0,0.0),linewidth=lw1)
	    Makie.lines!(ax1, 0..pi, x -> -exp(-2*x),
	        color = Makie.RGB(0.8,0.0,0.0),linewidth=lw1)
	    Makie.band!(ax1,[-pi;0],[1;1],[-1;-1],
	        color = (Makie.RGB(0.8,0.0,0.0),0.2))
	    Makie.band!(ax1,LinRange(0,pi,50),
	        exp.(-2 .* (LinRange(0,pi,50))),
	        -exp.(-2 .* (LinRange(0,pi,50))),
	        color = (Makie.RGB(0.8,0.0,0.0),0.2))
	    # Axis 2
	    Makie.lines!(ax2,-pi..3.5, x -> 0,color = arrowcolor,linewidth=lw2)
	    Makie.scatter!(ax2, 3.7, 0,
	        marker=rightcarvedarrow, markersize=arrowsize, color=arrowcolor)
	    Makie.lines!(ax2,[0;0], [-1;1.5],color = arrowcolor,linewidth=lw2)
	    Makie.scatter!(ax2, 0, 1.7,
	        marker=upcarvedarrow, markersize=arrowsize, color=arrowcolor)
	    Makie.lines!(ax2, 0..pi, x -> 1,color=Makie.RGB(1.0,0.8,0.0),linewidth=lw1)
	    Makie.band!(ax2,[0;pi],[1;1],[0;0],color=(Makie.RGB(1.0,0.8,0.0),0.2))
	    # Axis 3
	    Makie.lines!(ax3,-pi..3.5, x -> 0,color = arrowcolor,linewidth=lw2)
	    Makie.scatter!(ax3, 3.7, 0,
	        marker=rightcarvedarrow, markersize=arrowsize, color=arrowcolor)
	    Makie.lines!(ax3,[0;0], [-1;1.5],color = arrowcolor,linewidth=lw2)
	    Makie.scatter!(ax3, 0, 1.7,
	        marker=upcarvedarrow, markersize=arrowsize, color=arrowcolor)
	    Makie.lines!(ax3, -pi..pi, x -> sin(20*x),color = :black,linewidth=lw2)
	    Makie.lines!(ax3, -pi..pi, x -> 1,color = :black,linewidth=lw1)
	    Makie.lines!(ax3, -pi..pi, x -> -1,color = :black,linewidth=lw1)
	    Makie.band!(ax3,[-pi;pi],[1;1],[-1;-1],color=(:black,0.2))
	    
	    # Axis 4
	    Receiver_image = load(joinpath(ROOT_PROJECT,"Figures/Support/Receiver.png"))
	    Makie.image!(ax4,Receiver_image')
	    # Axis 5
	    Transistor_image = load(joinpath(ROOT_PROJECT,"Figures/Support/Transistor.png"))
	    Makie.image!(ax5,Transistor_image')
	    # Axis 6
	    Loudspeaker_image = load(joinpath(ROOT_PROJECT,"Figures/Support/Loudspeaker.png"))
	    Makie.image!(ax6,Loudspeaker_image')
	
	    # Axis 7
	    Makie.lines!(ax7,-pi..3.5, x -> 0,color = arrowcolor,linewidth=lw2)
	    Makie.scatter!(ax7, 3.7, 0,
	        marker=rightcarvedarrow, markersize=arrowsize, color=arrowcolor)
	    Makie.lines!(ax7,[0;0], [-1;1.5],color = arrowcolor,linewidth=lw2)
	    Makie.scatter!(ax7, 0, 1.7,
	        marker=upcarvedarrow, markersize=arrowsize, color=arrowcolor)
	    Makie.lines!(ax7, -pi..pi, x -> 1/(1+exp(-8*(x-0.5)))*sin(20*x),
	        color = Makie.RGB(0.0,0.5,1.0),linewidth=lw2)
	    Makie.lines!(ax7, -pi..pi, x -> 1/(1+exp(-8*(x-0.5))),
	        color = Makie.RGB(0.0,0.5,1.0),linewidth=lw1)
	    Makie.lines!(ax7, -pi..pi, x -> -1/(1+exp(-8*(x-0.5))),
	        color = Makie.RGB(0.0,0.5,1.0),linewidth=lw1)
	    Makie.band!(ax7,LinRange(-pi,pi,100),
	        1 ./ (1 .+ exp.(-8 .* (LinRange(-pi,pi,100) .- 0.5))),
	        -1 ./ (1 .+ exp.(-8 .* (LinRange(-pi,pi,100) .- 0.5))),
	        color = (Makie.RGB(0.0,0.5,1.0),0.2))
	    # Axis 8
	    Makie.lines!(ax8,-pi..3.5, x -> 0,color = arrowcolor,linewidth=lw2)
	    Makie.scatter!(ax8, 3.7, 0,
	        marker=rightcarvedarrow, markersize=arrowsize, color=arrowcolor)
	    Makie.lines!(ax8,[0;0], [-1;1.5],color = arrowcolor,linewidth=lw2)
	    Makie.scatter!(ax8, 0, 1.7,
	        marker=upcarvedarrow, markersize=arrowsize, color=arrowcolor)
	    Makie.lines!(ax8, -pi..pi, x -> 1/(1+exp(-8*(x-0.5)))*sin(20*x),
	        color=Makie.RGB(1.0,0.8,0.0),linewidth=lw2)
	    Makie.lines!(ax8, -pi..pi, x -> 1/(1+exp(-8*(x-0.5))),
	        color=Makie.RGB(1.0,0.8,0.0),linewidth=lw1)
	    Makie.lines!(ax8, -pi..pi, x -> -1/(1+exp(-8*(x-0.5))),
	        color=Makie.RGB(1.0,0.8,0.0),linewidth=lw1)
	    Makie.band!(ax8,LinRange(-pi,pi,100),
	        1 ./ (1 .+ exp.(-8 .* (LinRange(-pi,pi,100) .- 0.5))),
	        -1 ./ (1 .+ exp.(-8 .* (LinRange(-pi,pi,100) .- 0.5))),
	        color=(Makie.RGB(1.0,0.8,0.0),0.2))
	    # Axis 9
	    # Makie.lines!(ax9,-pi..3.5, x -> 0,color = arrowcolor,linewidth=lw2)
	    # Makie.scatter!(ax9, 3.7, 0,
	    #     marker=rightcarvedarrow, markersize=arrowsize, color=arrowcolor)
	    # Makie.lines!(ax9,[0;0], [-1;1.5],color = arrowcolor,linewidth=lw2)
	    # Makie.scatter!(ax9, 0, 1.7,
	    #     marker=upcarvedarrow, markersize=arrowsize, color=arrowcolor)
	    # Makie.lines!(ax9, -pi..pi, x -> sin(20*x),color = :black,linewidth=lw2)
	    # Makie.lines!(ax9, -pi..pi, x -> 1,color = :black,linewidth=lw1)
	    # Makie.lines!(ax9, -pi..pi, x -> -1,color = :black,linewidth=lw1)
	    # Makie.band!(ax9,[-pi;pi],[1;1],[-1;-1],color=(:black,0.2))
	
	
	    Makie.text!(ax1, Point3f(0.5, 1.03, 0), text = "wave", space = :relative, color = Makie.RGB(0.8,0.0,0.0), align = (:left,:top))
	    Makie.text!(ax1, Point3f(0.4, 1.03, 0), text = "reflected", space = :relative, color = Makie.RGB(0.8,0.0,0.0), align = (:right,:top))
	    Makie.text!(ax1, Point3f(0.95, 0.3, 0), text = "time", space = :relative, color = :black, align = (:right,:top))
	    Makie.text!(ax2, Point3f(0.5, 1.03, 0), text = "flow", space = :relative, color = Makie.RGB(1.0,0.8,0.0), align = (:left,:top))
	    Makie.text!(ax2, Point3f(0.85, 0.72, 0), text = "on state", space = :relative, color = :black, align = (:right,:top))
	    Makie.text!(ax2, Point3f(0.4, 0.72, 0), text = "off state", space = :relative, color = :black, align = (:right,:top))
	    Makie.text!(ax2, Point3f(0.95, 0.3, 0), text = "time", space = :relative, color = :black, align = (:right,:top))
	    Makie.text!(ax3, Point3f(0.5, 1.08, 0), text = "wave", space = :relative, color = :black, align = (:left,:top))
	    Makie.text!(ax3, Point3f(0.4, 1.08, 0), text = "incident", space = :relative, color = :black, align = (:right,:top))
	    Makie.text!(ax7, Point3f(0.5, 1.03, 0), text = "wave", space = :relative, color = Makie.RGB(0.0,0.5,1.0), align = (:left,:top))
	    Makie.text!(ax7, Point3f(0.43, 1.03, 0), text = "transmitt.", space = :relative, color = Makie.RGB(0.0,0.5,1.0), align = (:right,:top))
	    Makie.text!(ax8, Point3f(0.4, 1.03, 0), text = "cavity", space = :relative, color = Makie.RGB(1.0,0.8,0.0), align = (:right,:top))
	    Makie.text!(ax8, Point3f(0.5, 1.03, 0), text = "pressure", space = :relative, color = Makie.RGB(1.0,0.8,0.0), align = (:left,:top))
	    # Makie.text!(ax9, Point3f(0.4, 1.08, 0), text = "incident", space = :relative, color = :black, align = (:right,:top))
	    # Makie.text!(ax9, Point3f(0.5, 1.08, 0), text = "wave", space = :relative, color = :black, align = (:left,:top))
	    return fig
	end
	
	function plot_scattering(f_vec, R_noflow_thy, T_noflow_thy, R_noflow_exp, T_noflow_exp,
	                        R_low_s_thy, T_low_s_thy, R_high_s_thy, T_high_s_thy,
	                        R_low_s_exp, T_low_s_exp, R_high_s_exp, T_high_s_exp,
	                        R_low_fl_thy, T_low_fl_thy, R_high_fl_thy, T_high_fl_thy,
	                        R_low_fl_exp, T_low_fl_exp, R_high_fl_exp, T_high_fl_exp,
	                        R_noflow_thy_i, T_noflow_thy_i, R_noflow_exp_i, T_noflow_exp_i,
	                        R_low_s_thy_i, T_low_s_thy_i, R_high_s_thy_i, T_high_s_thy_i,
	                        R_low_s_exp_i, T_low_s_exp_i, R_high_s_exp_i, T_high_s_exp_i,
	                        R_low_fl_thy_i, T_low_fl_thy_i, R_high_fl_thy_i, T_high_fl_thy_i,
	                        R_low_fl_exp_i, T_low_fl_exp_i, R_high_fl_exp_i, T_high_fl_exp_i)
	    
	    # Set theme with font specifications and label padding
	    CairoMakie.set_theme!(
	        theme_latexfonts(),
	        fontsize = 10,
	        Axis = (
	            xlabelsize = 10,
	            xticklabelsize = 10,
	            xlabelpadding = 2,
	            xticklabelpad = 1,
	            xticksvisible = false,
	            xtickwidth = 1,
	            xminorgridvisible = true,
	            xminorticksvisible = false,
	            xminorticks = f_vec[1]:f_vec[end],
	            yticks = ([0.0,0.5,1.0,1.5,2.0], ["0"," ","1"," ","2"]),
	            ylabel = "transmission, reflection (−)",
	            ylabelsize = 10,
	            yticklabelsize = 10,
	            ylabelpadding = 5,
	            yticklabelpad = 2,
	            yticksvisible = false,
	            ytickwidth = 1,
	            yminorgridvisible = true,
	            yminorticksvisible = false,
	            yminorticks = 0.0:0.1:2.0,
	            titlesize = 10,
	            alignmode = Mixed(top = Makie.Protrusion(2)),
	            limits = (f_vec[1]+5, f_vec[end]-5, 0.0, 2.0),
	            width = 150,
	            height = 150,
	        )
	    )
	
	    # Define common plot parameters
	    low_colors = (Makie.RGB(0.5, 0.0, 0.0), Makie.RGB(0.0, 0.0, 0.8))
	    high_colors = (Makie.RGB(0.8, 0.0, 0.0), Makie.RGB(0.0, 0.5, 1.0))
	    linewidths = (1, 2)
	    linestyles = ((:dot, 1), (:solid, 1))
	    markers = (:circle, :rect)
	    markersizes = (3, 6)
	    strokewidths = (0.5, 0.5)
	    strokecolors = (:black, :black)
	
	    supportlinewidth = 0.5
	    supportlinestyle = (:dash,2)
	    supportlinecolor = :black
	    dimensionlinewidth = 1.0
	    dimensionlinestyle = :solid
	    dimensionlinecolor = :black
	    arrowsize = 8
	    arrowcolor = :black
	    leftarrow = CairoMakie.Polygon(Point2f[(0, 0), (1, 0.25), (1, -0.25)])
	    rightarrow = CairoMakie.Polygon(Point2f[(0, 0), (-1, 0.25), (-1, -0.25)])
	    leftcarvedarrow = CairoMakie.Polygon(Point2f[(0, 0), (1, 0.25), (0.75, 0), (1, -0.25)])
	    rightcarvedarrow = CairoMakie.Polygon(Point2f[(0, 0), (-1, 0.25), (-0.75, 0), (-1, -0.25)])
	    bottomcarvedarrow = CairoMakie.Polygon(Point2f[(0, 0), (0.25, 1), (0, 0.75), (-0.25, 1)])
	
	    # Create figure with adjusted dimensions
	    fig = CairoMakie.Figure(size = (510, 420))
	
	    # Create axes
	    ax1 = CairoMakie.Axis(fig[2, 1],
	        xlabel = "",
	    )
	
	    ax2 = CairoMakie.Axis(fig[2, 2],
	        xlabel = "",
	    )
	
	    ax3 = CairoMakie.Axis(fig[2, 3],
	        xlabel = "",
	    )
	
	    ax4 = CairoMakie.Axis(fig[4, 1],
	        xlabel = "",
	        alignmode = Mixed(bottom = Makie.Protrusion(27)),
	    )
	
	    ax5 = CairoMakie.Axis(fig[4, 2],
	        xlabel = "incident frequency, 𝑓 (Hz)",
	        alignmode = Mixed(bottom = Makie.Protrusion(27)),
	    )
	
	    ax6 = CairoMakie.Axis(fig[4, 3],
	        xlabel = "",
	        alignmode = Mixed(bottom = Makie.Protrusion(27)),
	    )
	
	    ax_inset1 = Axis(fig[1, 1],
	    width=79.95,
	    height=45,
	    halign=0.5,
	    valign=1,
	    backgroundcolor = :transparent,
	    leftspinevisible = false,
	    rightspinevisible = false,
	    bottomspinevisible = false,
	    topspinevisible = false,
	    limits = (nothing, nothing),
	    aspect = DataAspect(),
	    yreversed = true
	    )
	    hidedecorations!(ax_inset1)
	    ax_inset2 = Axis(fig[1, 2],
	    width=79.95,
	    height=45,
	    halign=0.5,
	    valign=1,
	    backgroundcolor = :transparent,
	    leftspinevisible = false,
	    rightspinevisible = false,
	    bottomspinevisible = false,
	    topspinevisible = false,
	    limits = (nothing, nothing),
	    aspect = DataAspect(),
	    yreversed = true
	    )
	    hidedecorations!(ax_inset2)
	    ax_inset3 = Axis(fig[1, 3],
	    width=79.95,
	    height=45,
	    halign=0.5,
	    valign=1,
	    backgroundcolor = :transparent,
	    leftspinevisible = false,
	    rightspinevisible = false,
	    bottomspinevisible = false,
	    topspinevisible = false,
	    limits = (nothing, nothing),
	    aspect = DataAspect(),
	    yreversed = true
	    )
	    hidedecorations!(ax_inset3)
	    ax_inset4 = Axis(fig[3, 1],
	    width=79.95,
	    height=45,
	    halign=0.5,
	    valign=1,
	    backgroundcolor = :transparent,
	    leftspinevisible = false,
	    rightspinevisible = false,
	    bottomspinevisible = false,
	    topspinevisible = false,
	    limits = (nothing, nothing),
	    aspect = DataAspect(),
	    alignmode = Mixed(top = Makie.Protrusion(2), bottom = Makie.Protrusion(1)),
	    yreversed = true
	    )
	    hidedecorations!(ax_inset4)
	    ax_inset5 = Axis(fig[3, 2],
	    width=79.95,
	    height=45,
	    halign=0.5,
	    valign=1,
	    backgroundcolor = :transparent,
	    leftspinevisible = false,
	    rightspinevisible = false,
	    bottomspinevisible = false,
	    topspinevisible = false,
	    limits = (nothing, nothing),
	    aspect = DataAspect(),
	    alignmode = Mixed(top = Makie.Protrusion(2), bottom = Makie.Protrusion(1)),
	    yreversed = true
	    )
	    hidedecorations!(ax_inset5)
	    ax_inset6 = Axis(fig[3, 3],
	    width=79.95,
	    height=45,
	    halign=0.5,
	    valign=1,
	    backgroundcolor = :transparent,
	    leftspinevisible = false,
	    rightspinevisible = false,
	    bottomspinevisible = false,
	    topspinevisible = false,
	    limits = (nothing, nothing),
	    aspect = DataAspect(),
	    alignmode = Mixed(top = Makie.Protrusion(2), bottom = Makie.Protrusion(1)),
	    yreversed = true
	    )
	    hidedecorations!(ax_inset6)
	
	    # Link axes and hide decorations
	    CairoMakie.linkyaxes!(ax1, ax2, ax3)
	    CairoMakie.linkyaxes!(ax4, ax5, ax6)
	    CairoMakie.linkxaxes!(ax4, ax1)
	    CairoMakie.linkxaxes!(ax5, ax2)
	    CairoMakie.linkxaxes!(ax6, ax3)
	    CairoMakie.hidexdecorations!(ax1, grid=false, minorgrid=false)
	    CairoMakie.hidedecorations!(ax2, grid=false, minorgrid=false)
	    CairoMakie.hidedecorations!(ax3, grid=false, minorgrid=false)
	    CairoMakie.hideydecorations!(ax5, grid=false, minorgrid=false)
	    CairoMakie.hideydecorations!(ax6, grid=false, minorgrid=false)
	
	    # First subplot (No Flow)
	    CairoMakie.band!(ax1, f_vec, 0, 1, color=:black, alpha=0.4)
	    CairoMakie.lines!(ax1, f_vec, R_noflow_thy, 
	        color=high_colors[1], linewidth=linewidths[1], linestyle=linestyles[1])
	    CairoMakie.lines!(ax1, f_vec, T_noflow_thy, 
	        color=high_colors[2], linewidth=linewidths[2], linestyle=linestyles[2])
	    CairoMakie.scatter!(ax1, f_vec, R_noflow_exp,
	        marker=markers[1], markersize=markersizes[1],
	        color=high_colors[1], strokewidth = strokewidths[1], strokecolor = strokecolors[1])
	    CairoMakie.scatter!(ax1, f_vec[1:2:end], T_noflow_exp[1:2:end],
	        marker=markers[2], markersize=markersizes[2],
	        color=high_colors[2], strokewidth = strokewidths[2], strokecolor = strokecolors[2])
	
	    # Second subplot (Low/High Amplitude)
	    CairoMakie.band!(ax2, f_vec, 0, 1, color=:black, alpha=0.4)
	    CairoMakie.lines!(ax2, f_vec, R_low_s_thy, 
	        color=low_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], label=:none)
	    CairoMakie.lines!(ax2, f_vec, R_high_s_thy,
	        color=high_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], label=:none)
	    CairoMakie.lines!(ax2, f_vec, T_low_s_thy, 
	        color=low_colors[2], linewidth=linewidths[2], linestyle=linestyles[2], label=:none)
	    CairoMakie.lines!(ax2, f_vec, T_high_s_thy,
	        color=high_colors[2], linewidth=linewidths[2], linestyle=linestyles[2], label=:none)
	    CairoMakie.scatter!(ax2, f_vec, R_low_s_exp,
	        marker=markers[1], markersize=markersizes[1],
	        color=low_colors[1], strokewidth = strokewidths[1], strokecolor = strokecolors[1], label=:none)
	    CairoMakie.scatter!(ax2, f_vec, R_high_s_exp,
	        marker=markers[1], markersize=markersizes[1],
	        color=high_colors[1], strokewidth = strokewidths[1], strokecolor = strokecolors[1], label=:none)
	    CairoMakie.scatter!(ax2, f_vec[[1:20;22:2:38;39:61]], T_low_s_exp[[1:20;22:2:38;39:61]],
	        marker=markers[2], markersize=markersizes[2],
	        color=low_colors[2], strokewidth = strokewidths[2], strokecolor = strokecolors[2], label=:none)
	    CairoMakie.scatter!(ax2, f_vec[[1:18;20:2:40;41:61]], T_high_s_exp[[1:18;20:2:40;41:61]],
	        marker=markers[2], markersize=markersizes[2],
	        color=high_colors[2], strokewidth = strokewidths[2], strokecolor = strokecolors[2], label=:none)
	
	    # Third subplot (Low/High Flow)
	    CairoMakie.band!(ax3, f_vec, 0, 1, color=:black, alpha=0.4)
	    CairoMakie.lines!(ax3, f_vec, R_low_fl_thy, 
	        color=low_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], label=:none)
	    CairoMakie.lines!(ax3, f_vec, R_high_fl_thy,
	        color=high_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], label=:none)
	    CairoMakie.lines!(ax3, f_vec, T_low_fl_thy, 
	        color=low_colors[2], linewidth=linewidths[2], linestyle=linestyles[2], label=:none)
	    CairoMakie.lines!(ax3, f_vec, T_high_fl_thy,
	        color=high_colors[2], linewidth=linewidths[2], linestyle=linestyles[2], label=:none)
	    CairoMakie.scatter!(ax3, f_vec, R_low_fl_exp,
	        marker=markers[1], markersize=markersizes[1],
	        color=low_colors[1], strokewidth = strokewidths[1], strokecolor = strokecolors[1], label=:none)
	    CairoMakie.scatter!(ax3, f_vec, R_high_fl_exp,
	        marker=markers[1], markersize=markersizes[1],
	        color=high_colors[1], strokewidth = strokewidths[1], strokecolor = strokecolors[1], label=:none)
	    CairoMakie.scatter!(ax3, f_vec[[1:16;18:2:38;39:61]], T_low_fl_exp[[1:16;18:2:38;39:61]],
	        marker=markers[2], markersize=markersizes[2],
	        color=low_colors[2], strokewidth = strokewidths[2], strokecolor = strokecolors[2], label=:none)
	    CairoMakie.scatter!(ax3, f_vec[[1:20;22:2:42;43:61]], T_high_fl_exp[[1:20;22:2:42;43:61]],
	        marker=markers[2], markersize=markersizes[2],
	        color=high_colors[2], strokewidth = strokewidths[2], strokecolor = strokecolors[2], label=:none)
	
	    # Fourth subplot (No Flow inverse)
	    CairoMakie.band!(ax4, f_vec, 0, 1, color=:black, alpha=0.4)
	    CairoMakie.lines!(ax4, f_vec, R_noflow_thy_i, 
	        color=high_colors[1], linewidth=linewidths[1], linestyle=linestyles[1])
	    CairoMakie.lines!(ax4, f_vec, T_noflow_thy_i, 
	        color=high_colors[2], linewidth=linewidths[2], linestyle=linestyles[2])
	    CairoMakie.scatter!(ax4, f_vec, R_noflow_exp_i,
	        marker=markers[1], markersize=markersizes[1],
	        color=high_colors[1], strokewidth = strokewidths[1], strokecolor = strokecolors[1])
	    CairoMakie.scatter!(ax4, f_vec[1:2:end], T_noflow_exp_i[1:2:end],
	        marker=markers[2], markersize=markersizes[2],
	        color=high_colors[2], strokewidth = strokewidths[2], strokecolor = strokecolors[2])
	
	    # Fifth subplot (Low/High Amplitude inverse)
	    CairoMakie.band!(ax5, f_vec, 0, 1, color=:black, alpha=0.4)
	    CairoMakie.lines!(ax5, f_vec, R_low_s_thy_i, 
	        color=low_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], label=:none)
	    CairoMakie.lines!(ax5, f_vec, R_high_s_thy_i,
	        color=high_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], label=:none)
	    CairoMakie.lines!(ax5, f_vec, T_low_s_thy_i, 
	        color=low_colors[2], linewidth=linewidths[2], linestyle=linestyles[2], label=:none)
	    CairoMakie.lines!(ax5, f_vec, T_high_s_thy_i,
	        color=high_colors[2], linewidth=linewidths[2], linestyle=linestyles[2], label=:none)
	    CairoMakie.scatter!(ax5, f_vec, R_low_s_exp_i,
	        marker=markers[1], markersize=markersizes[1],
	        color=low_colors[1], strokewidth = strokewidths[1], strokecolor = strokecolors[1], label=:none)
	    CairoMakie.scatter!(ax5, f_vec, R_high_s_exp_i,
	        marker=markers[1], markersize=markersizes[1],
	        color=high_colors[1], strokewidth = strokewidths[1], strokecolor = strokecolors[1], label=:none)
	    CairoMakie.scatter!(ax5, f_vec, T_low_s_exp_i,
	        marker=markers[2], markersize=markersizes[2],
	        color=low_colors[2], strokewidth = strokewidths[2], strokecolor = strokecolors[2], label=:none)
	    CairoMakie.scatter!(ax5, f_vec, T_high_s_exp_i,
	        marker=markers[2], markersize=markersizes[2],
	        color=high_colors[2], strokewidth = strokewidths[2], strokecolor = strokecolors[2], label=:none)
	
	    # Sixth subplot (Low/High Flow inverse)
	    CairoMakie.band!(ax6, f_vec, 0, 1, color=:black, alpha=0.4)
	    CairoMakie.lines!(ax6, f_vec, R_low_fl_thy_i, 
	        color=low_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], label=:none)
	    CairoMakie.lines!(ax6, f_vec, R_high_fl_thy_i,
	        color=high_colors[1], linewidth=linewidths[1], linestyle=linestyles[1], label=:none)
	    CairoMakie.lines!(ax6, f_vec, T_low_fl_thy_i, 
	        color=low_colors[2], linewidth=linewidths[2], linestyle=linestyles[2], label=:none)
	    CairoMakie.lines!(ax6, f_vec, T_high_fl_thy_i,
	        color=high_colors[2], linewidth=linewidths[2], linestyle=linestyles[2], label=:none)
	    CairoMakie.scatter!(ax6, f_vec, R_low_fl_exp_i,
	        marker=markers[1], markersize=markersizes[1],
	        color=low_colors[1], strokewidth = strokewidths[1], strokecolor = strokecolors[1], label=:none)
	    CairoMakie.scatter!(ax6, f_vec, R_high_fl_exp_i,
	        marker=markers[1], markersize=markersizes[1],
	        color=high_colors[1], strokewidth = strokewidths[1], strokecolor = strokecolors[1], label=:none)
	    CairoMakie.scatter!(ax6, f_vec, T_low_fl_exp_i,
	        marker=markers[2], markersize=markersizes[2],
	        color=low_colors[2], strokewidth = strokewidths[2], strokecolor = strokecolors[2], label=:none)
	    CairoMakie.scatter!(ax6, f_vec, T_high_fl_exp_i,
	        marker=markers[2], markersize=markersizes[2],
	        color=high_colors[2], strokewidth = strokewidths[2], strokecolor = strokecolors[2], label=:none)
	
	    # Subplot labels
	    # Panel labels
	    CairoMakie.text!(ax1, Point3f(0.01, 0.99, 0), text = "(a)", space = :relative, color = :black, align = (:left,:top))
	    CairoMakie.text!(ax2, Point3f(0.01, 0.99, 0), text = "(b)", space = :relative, color = :black, align = (:left,:top))
	    CairoMakie.text!(ax3, Point3f(0.01, 0.99, 0), text = "(c)", space = :relative, color = :black, align = (:left,:top))
	    CairoMakie.text!(ax4, Point3f(0.01, 0.99, 0), text = "(d)", space = :relative, color = :black, align = (:left,:top))
	    CairoMakie.text!(ax5, Point3f(0.01, 0.99, 0), text = "(e)", space = :relative, color = :black, align = (:left,:top))
	    CairoMakie.text!(ax6, Point3f(0.01, 0.99, 0), text = "(f)", space = :relative, color = :black, align = (:left,:top))
	
	    # Legend
	    Box(fig[2, 1], cornerradius=5, width=80, height=50, halign=0.5, valign=0.9,
	        strokewidth=1.0, strokecolor=:black, color=RGBf(1.0, 1.0, 1.0))
	    ax_legend = Axis(fig[2, 1],
	        width=80,
	        height=50,
	        halign=0.5,
	        valign=0.9,
	        backgroundcolor = :transparent,
	        leftspinevisible = false,
	        rightspinevisible = false,
	        bottomspinevisible = false,
	        topspinevisible = false,
	        limits = (0.0,1.0,0.0,1.0),
	        )
	    hidedecorations!(ax_legend)
	    CairoMakie.text!(ax_legend, 0.5, 0.99,
	        text = "transmission", color = high_colors[2], align = (:center,:top))
	    CairoMakie.lines!(ax_legend,[0.05;0.2],0.65*ones(2,),
	        color=high_colors[2], linewidth=linewidths[2], linestyle=linestyles[2])
	    CairoMakie.text!(ax_legend, 0.25, 0.65,
	        text = "theory", color = :black, align = (:left,:center))
	    CairoMakie.scatter!(ax_legend,0.68,0.65,
	        marker=markers[2], markersize=markersizes[2],
	        color=high_colors[2], strokewidth = strokewidths[2], strokecolor = strokecolors[2])
	    CairoMakie.text!(ax_legend, 0.75, 0.65,
	        text = "exp.", color = :black, align = (:left,:center))
	    CairoMakie.text!(ax_legend, 0.5, 0.45,
	        text = "reflection", color = high_colors[1], align = (:center,:top))
	    CairoMakie.lines!(ax_legend,[0.05;0.2],0.15*ones(2,),
	        color=high_colors[1], linewidth=linewidths[1], linestyle=linestyles[1])
	    CairoMakie.text!(ax_legend, 0.25, 0.15,
	        text = "theory", color = :black, align = (:left,:center))
	    CairoMakie.scatter!(ax_legend,0.68,0.15,
	        marker=markers[1], markersize=markersizes[1],
	        color=high_colors[1], strokewidth = strokewidths[1], strokecolor = strokecolors[1])
	    CairoMakie.text!(ax_legend, 0.75, 0.15,
	        text = "exp.", color = :black, align = (:left,:center))
	
	    # Excitation amplitude arrow
	    CairoMakie.lines!(ax2,1135*ones(2,),[0.7; 1.5],
	        linewidth=dimensionlinewidth, linestyle=dimensionlinestyle, color=dimensionlinecolor, label=:none)
	    CairoMakie.scatter!(ax2, 1135, 0.65,
	        marker=bottomcarvedarrow, markersize=arrowsize, color=arrowcolor)
	    CairoMakie.text!(ax2, 1135.2, 1.5,
	        text = L"||s_p^\mathrm{+}\rangle|", color = :black, align = (:left,:top))
	
	    # Synchronization region
	    CairoMakie.lines!(ax3,f_vec[argmax(R_high_fl_exp)]*ones(2,),maximum(R_high_fl_exp)*[1;1.1],
	        linewidth=supportlinewidth, linestyle=supportlinestyle, color=supportlinecolor, label=:none)
	    CairoMakie.lines!(ax3,f_vec[argmax(T_high_fl_exp)+1]*ones(2,),[maximum(T_high_fl_exp);1.1*maximum(R_high_fl_exp)],
	        linewidth=supportlinewidth, linestyle=supportlinestyle, color=supportlinecolor, label=:none)
	    CairoMakie.lines!(ax3,[f_vec[argmax(R_high_fl_exp)]*1.0005; 0.9995*f_vec[argmax(T_high_fl_exp)+1]],1.05*maximum(R_high_fl_exp)*ones(2,),
	        linewidth=dimensionlinewidth, linestyle=dimensionlinestyle, color=dimensionlinecolor, label=:none)
	    CairoMakie.scatter!(ax3, f_vec[argmax(R_high_fl_exp)], 1.05*maximum(R_high_fl_exp),
	        marker=leftarrow, markersize=arrowsize, color=arrowcolor)
	    CairoMakie.scatter!(ax3, f_vec[argmax(T_high_fl_exp)+1], 1.05*maximum(R_high_fl_exp),
	        marker=rightarrow, markersize=arrowsize, color=arrowcolor)
	    CairoMakie.text!(ax3, (f_vec[argmax(R_high_fl_exp)]+f_vec[argmax(T_high_fl_exp)+1])/2, 1.08*maximum(R_high_fl_exp),
	        text = "synchronization", color = :black, align = (:center,:bottom))
	
	    # Flowrate arrow
	    CairoMakie.lines!(ax3,[1126; 1132],1.2*ones(2,),
	        linewidth=dimensionlinewidth, linestyle=dimensionlinestyle, color=dimensionlinecolor, label=:none)
	    CairoMakie.scatter!(ax3, 1132.5, 1.2,
	        marker=rightcarvedarrow, markersize=arrowsize, color=arrowcolor)
	    CairoMakie.text!(ax3, 1133, 1.2,
	        text = "flow rate", color = :black, align = (:left,:center))
	
	    # Insets
	    Inset1 = load(joinpath(ROOT_PROJECT,"Figures/Support/Inset_1_1.png"))
	    Inset2 = load(joinpath(ROOT_PROJECT,"Figures/Support/Inset_1_2.png"))
	    Inset3 = load(joinpath(ROOT_PROJECT,"Figures/Support/Inset_1_3.png"))
	    Inset4 = load(joinpath(ROOT_PROJECT,"Figures/Support/Inset_2_1.png"))
	    Inset5 = load(joinpath(ROOT_PROJECT,"Figures/Support/Inset_2_2.png"))
	    Inset6 = load(joinpath(ROOT_PROJECT,"Figures/Support/Inset_2_3.png"))
	    CairoMakie.image!(ax_inset1,Inset1')
	    CairoMakie.image!(ax_inset2,Inset2')
	    CairoMakie.image!(ax_inset3,Inset3')
	    CairoMakie.image!(ax_inset4,Inset4')
	    CairoMakie.image!(ax_inset5,Inset5')
	    CairoMakie.image!(ax_inset6,Inset6')
	
	    # Adjust gaps
	    CairoMakie.rowgap!(fig.layout, 0)
	    CairoMakie.colgap!(fig.layout, 18)
	
	    # Reset theme to prevent side effects
	    CairoMakie.set_theme!()
	
	    return fig
	end
	
	function plot_scattering_amplitude_sweep(f_vec, s_smap_exp, T_smap_exp, R_smap_exp,
	                                        s_smap_exp_i, T_smap_exp_i, R_smap_exp_i)
	    # Data extraction
	    f = f_vec[11:51]*ones(1,65)
	    s = s_smap_exp[11:51, 1:65]
	    T = T_smap_exp[11:51, 1:65]
	    R = R_smap_exp[11:51, 1:65]
	    f_i = f_vec[11:51]*ones(1,53)
	    s_i = s_smap_exp_i[11:51, 1:53]
	    T_i = T_smap_exp_i[11:51, 1:53]
	    R_i = R_smap_exp_i[11:51, 1:53]
	
	    x_min = minimum(f)
	    x_max = maximum(f)
	    y_min = maximum(s[:,1])
	    y_max = minimum(s[:,end])
	    z_min = -1
	    z_max = 2
	
	    fontsize = 10
	
	    # Set theme with font specifications and labelpadding
	    Makie.set_theme!(
	        theme_latexfonts(),
	        Axis3 = (
	            xlabel = L"        frequency,\n         $f$ (Hz)",
	            ylabel = L"incident amplitude,     \n         $||s_p^\mathrm{+}\rangle|$ (Pa)                ",
	            zlabel = L"transmission, $T~(-)$",
	            xlabelsize = fontsize,
	            ylabelsize = fontsize,
	            zlabelsize = fontsize,
	            xlabelcolor = :black,
	            ylabelcolor = :black,
	            zlabelcolor = :black,
	            xticklabelsize = fontsize,
	            yticklabelsize = fontsize,
	            zticklabelsize = fontsize,
	            xticklabelcolor = :black,
	            yticklabelcolor = :black,
	            zticklabelcolor = :black,
	            # xticks = (x_min:5:x_max, ["" for i in x_min:5:x_max]),
	            # yticks = (y_min:y_max, ["" for i in y_min:y_max]),
	            zticks = (z_min:z_max,[""; "0"; "1"; "2"]),
	            xgridwidth = 1,
	            ygridwidth = 1,
	            zgridwidth = 1,
	            xticksvisible = false,
	            yticksvisible = false,
	            zticksvisible = false,
	            xticklabelpad = -0.5 * fontsize,
	            yticklabelpad = -0.4 * fontsize,
	            zticklabelpad = -0.2 * fontsize,
	            # xlabelrotation = 0,
	            # ylabelrotation = 0,
	            # zlabelrotation = 0,
	            xlabeloffset = 2.0 * fontsize,
	            ylabeloffset = 1.3 * fontsize,
	            zlabeloffset = 1.2 * fontsize,
	            xreversed = false,
	            yreversed = false,
	            xspinewidth = 1,
	            yspinewidth = 1,
	            zspinewidth = 1,
	            limits = ([x_min, x_max], [y_min, y_max], [z_min, z_max]),
	            aspect = (1.0, 1.0, 1.0),
	            azimuth = pi / 180 * 230,
	            elevation = pi / 180 * 31,
	            width = 190,
	            height = 190,
	        ),
	        Colorbar = (
	            labelsize = 10,
	            ticklabelsize = 10,
	            width = 8,
	            height = Relative(1.0),
	            tickwidth = 1,
	            ticklabelpad = 2,
	            labelpadding = 5,
	            ticksvisible = false,
	        )
	    )
	
	    # Create figure
	    fig = Makie.Figure(size = (510, 410))
	    # Left panel
	    lp = fig[1, 1] = GridLayout()
	    # Right panel
	    rp = fig[1, 2] = GridLayout()
	
	    #-------------- Left panel --------------#
	    #--------------- Top plot ---------------#
	    ax_l = Makie.Axis3(lp[1, 1],
	        xlabel = L"        frequency,\n         $f$ (Hz)",
	        ylabel = L"incident amplitude,     \n         $||s_p^\mathrm{+}\rangle|$ (Pa)                ",
	        zlabel = L"transmission, $T~(-)$",
	        alignmode = Mixed(top = Makie.Protrusion(0),bottom = Makie.Protrusion(9),
	        left = Makie.Protrusion(10),right = Makie.Protrusion(0)),)
	    # ax_l.yreversed = true
	    Makie.surface!(ax_l, f, s, T;
	        colormap = :linear_blue_5_95_c73_n256, color=T,
	        colorrange = [0.0; z_max],
	        shading = NoShading,
	        transparency=false)
	    Makie.lines!(ax_l, f[:,15], s[:,15],T[:,15];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_l, f[:,35], s[:,35],T[:,35];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_l, f[:,55], s[:,55],T[:,55];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    # Filled contour plot
	    levels = 0.0:0.5:z_max
	    cf = Makie.contourf!(ax_l, f, s, T,
	        colormap = :linear_blue_5_95_c73_n256,
	        levels = levels,
	        extendhigh = :auto,
	        transformation = (:xy, z_min),
	    )
	    # Contour lines with VALID label parameters
	    Makie.contour!(ax_l, f, s, T,
	        overdraw=true,
	        color = :white,
	        linewidth = 1.0,
	        levels = levels,
	        labels = false,
	        labelfont = :regular,
	        labelsize = 10,
	        labelcolor = :white,
	        transformation = (:xy, z_min),
	    )
	    # Colorbar with validated attributes
	    cb = Makie.Colorbar(lp[1:2, 2], cf,
	        label = L"transmission, $T~(-)$",
	        vertical = true,
	        ticks = 0:0.5:z_max,
	    )
	    #--------------- Bottom plot ---------------#
	    ax_i_l = Makie.Axis3(lp[2, 1],
	        limits = ([x_min, x_max], [maximum(s_i[:,1]), minimum(s_i[:,end])], [z_min, z_max]),
	        alignmode = Mixed(top = Makie.Protrusion(0),bottom = Makie.Protrusion(18),
	        left = Makie.Protrusion(10),right = Makie.Protrusion(0)),
	    )
	    # ax_i_l.yreversed = true
	    Makie.surface!(ax_i_l, f_i, s_i, T_i;
	        colormap = :linear_blue_5_95_c73_n256, color=T_i,
	        colorrange = [0.0; z_max],
	        shading = NoShading,
	        transparency=false)
	    Makie.lines!(ax_i_l, f_i[:,10], s_i[:,10],T_i[:,10];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_i_l, f_i[:,25], s_i[:,25],T_i[:,25];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_i_l, f_i[:,40], s_i[:,40],T_i[:,40];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    # Filled contour plot
	    Makie.contourf!(ax_i_l, f_i, s_i, T_i,
	        colormap = :linear_blue_5_95_c73_n256,
	        levels = levels,
	        extendhigh = :auto,
	        transformation = (:xy, z_min),
	    )
	    # Contour lines with VALID label parameters
	    Makie.contour!(ax_i_l, f_i, s_i, T_i,
	        overdraw=true,
	        color = :white,
	        linewidth = 1.0,
	        levels = levels,
	        labels = false,
	        labelfont = :regular,
	        labelsize = 10,
	        labelcolor = :white,
	        transformation = (:xy, z_min),
	    )
	    # Left panel layout adjustments
	    Makie.colgap!(lp, 5)
	    Makie.rowgap!(lp, 1)
	    # Left panel labels
	    Makie.text!(lp[1,1], Point3f(0.07, 0.88, 0), text = "(a)", space = :relative, fontsize = 10, color = :black, align = (:left,:top))
	    Makie.text!(lp[2,1], Point3f(0.07, 0.88, 0), text = "(c)", space = :relative, fontsize = 10, color = :black, align = (:left,:top))
	
	    #-------------- Right panel --------------#
	    #--------------- Top plot ---------------#
	    ax_r = Makie.Axis3(rp[1, 1],
	        xlabel = L"        frequency,\n         $f$ (Hz)",
	        ylabel = L"incident amplitude,     \n         $||s_p^\mathrm{+}\rangle|$ (Pa)                ",
	        zlabel = L"reflection, $R~(-)$",
	        alignmode = Mixed(top = Makie.Protrusion(0),bottom = Makie.Protrusion(9),
	        left = Makie.Protrusion(0),right = Makie.Protrusion(0)),)
	    # ax_r.yreversed = true
	    Makie.surface!(ax_r, f, s, R;
	        colormap = :linear_ternary_red_0_50_c52_n256, color=R,
	        colorrange = [0.0; z_max],
	        shading = NoShading,
	        transparency=false)
	    Makie.lines!(ax_r, f[:,15], s[:,15],R[:,15];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_r, f[:,35], s[:,35],R[:,35];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_r, f[:,55], s[:,55],R[:,55];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    # Filled contour plot
	    levels = 0.0:0.5:z_max
	    cf = Makie.contourf!(ax_r, f, s, R,
	        colormap = :linear_ternary_red_0_50_c52_n256,
	        levels = levels,
	        extendhigh = :auto,
	        transformation = (:xy, z_min),
	    )
	    # Contour lines with VALID label parameters
	    Makie.contour!(ax_r, f, s, R,
	        overdraw=true,
	        color = :white,
	        linewidth = 1.0,
	        levels = levels,
	        labels = false,
	        labelfont = :regular,
	        labelsize = 10,
	        labelcolor = :white,
	        transformation = (:xy, z_min),
	    )
	    # Colorbar with validated attributes
	    cb = Makie.Colorbar(rp[1:2, 2], cf,
	        label = L"reflection, $R~(-)$",
	        vertical = true,
	        ticks = 0:0.5:z_max,
	    )
	    #--------------- Bottom plot ---------------#
	    ax_i_r = Makie.Axis3(rp[2, 1],
	        zlabel = L"reflection, $R~(-)$",
	        limits = ([x_min, x_max], [maximum(s_i[:,1]), minimum(s_i[:,end])], [z_min, z_max]),
	        alignmode = Mixed(top = Makie.Protrusion(0),bottom = Makie.Protrusion(18),
	        left = Makie.Protrusion(0),right = Makie.Protrusion(0)),
	    )
	    # ax_i_r.yreversed = true
	    Makie.surface!(ax_i_r, f_i, s_i, R_i;
	        colormap = :linear_ternary_red_0_50_c52_n256, color=R_i,
	        colorrange = [0.0; z_max],
	        shading = NoShading,
	        transparency=false)
	    Makie.lines!(ax_i_r, f_i[:,10], s_i[:,10],R_i[:,10];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_i_r, f_i[:,25], s_i[:,25],R_i[:,25];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_i_r, f_i[:,40], s_i[:,40],R_i[:,40];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    # Filled contour plot
	    Makie.contourf!(ax_i_r, f_i, s_i, R_i,
	        colormap = :linear_ternary_red_0_50_c52_n256,
	        levels = levels,
	        extendhigh = :auto,
	        transformation = (:xy, z_min),
	    )
	    # Contour lines with VALID label parameters
	    Makie.contour!(ax_i_r, f_i, s_i, R_i,
	        overdraw=true,
	        color = :white,
	        linewidth = 1.0,
	        levels = levels,
	        labels = false,
	        labelfont = :regular,
	        labelsize = 10,
	        labelcolor = :white,
	        transformation = (:xy, z_min),
	    )
	    # Left panel layout adjustments
	    Makie.colgap!(rp, 5)
	    Makie.rowgap!(rp, 1)
	    # Left panel labels
	    Makie.text!(rp[1,1], Point3f(0.07, 0.88, 0), text = "(b)", space = :relative, fontsize = 10, color = :black, align = (:left,:top))
	    Makie.text!(rp[2,1], Point3f(0.07, 0.88, 0), text = "(d)", space = :relative, fontsize = 10, color = :black, align = (:left,:top))
	
	    # Panel layout adjustments
	    Makie.colgap!(fig.layout, 0)
	
	    # Reset theme to prevent side effects
	    Makie.set_theme!()
	    
	    return fig
	end
	
	function plot_scattering_flow_sweep(f_vec, fl_vec, T_flmap_exp, R_flmap_exp,
	                                    fl_vec_i, T_flmap_exp_i, R_flmap_exp_i)
	    # Data extraction
	    f = f_vec[11:51]*ones(1,51)
	    s = ones(41,)*fl_vec'
	    T = T_flmap_exp[11:51, :]
	    R = R_flmap_exp[11:51, :]
	    f_i = f
	    s_i = ones(41,)*fl_vec_i'
	    T_i = T_flmap_exp_i[11:51, :]
	    R_i = R_flmap_exp_i[11:51, :]
	
	    x_min = minimum(f)
	    x_max = maximum(f)
	    y_min = minimum(s)
	    y_max = maximum(s)
	    z_min = -1
	    z_max = 2
	
	    fontsize = 10
	
	    # Set theme with font specifications and labelpadding
	    Makie.set_theme!(
	        theme_latexfonts(),
	        Axis3 = (
	            xlabel = L"        frequency,\n         $f$ (Hz)",
	            ylabel = L"flow rate,     \n         $\dot{Q}$ (l/min)               ",
	            zlabel = L"transmission, $T~(-)$",
	            xlabelsize = fontsize,
	            ylabelsize = fontsize,
	            zlabelsize = fontsize,
	            xlabelcolor = :black,
	            ylabelcolor = :black,
	            zlabelcolor = :black,
	            xticklabelsize = fontsize,
	            yticklabelsize = fontsize,
	            zticklabelsize = fontsize,
	            xticklabelcolor = :black,
	            yticklabelcolor = :black,
	            zticklabelcolor = :black,
	            # xticks = (x_min:5:x_max, ["" for i in x_min:5:x_max]),
	            yticks = (8.5:0.25:9.5, ["8.5" "" "9.0" "" "9.5"]),
	            zticks = (z_min:z_max,[""; "0"; "1"; "2"]),
	            xgridwidth = 1,
	            ygridwidth = 1,
	            zgridwidth = 1,
	            xticksvisible = false,
	            yticksvisible = false,
	            zticksvisible = false,
	            xticklabelpad = -0.5 * fontsize,
	            yticklabelpad = -0.4 * fontsize,
	            zticklabelpad = -0.2 * fontsize,
	            # xlabelrotation = 0,
	            # ylabelrotation = 0,
	            # zlabelrotation = 0,
	            xlabeloffset = 1.8 * fontsize,
	            ylabeloffset = 2.0 * fontsize,
	            zlabeloffset = 1.2 * fontsize,
	            xreversed = false,
	            yreversed = false,
	            xspinewidth = 1,
	            yspinewidth = 1,
	            zspinewidth = 1,
	            limits = ([x_min, x_max], [y_min, y_max], [z_min, z_max]),
	            aspect = (1.0, 1.0, 1.0),
	            azimuth = pi / 180 * 230,
	            elevation = pi / 180 * 31,
	            width = 190,
	            height = 190,
	            # alignmode = Mixed(top = Makie.Protrusion(0),bottom = Makie.Protrusion(9),left = Makie.Protrusion(8),right = Makie.Protrusion(0)),
	        ),
	        Colorbar = (
	            labelsize = 10,
	            ticklabelsize = 10,
	            width = 8,
	            height = Relative(1.0),
	            tickwidth = 1,
	            ticklabelpad = 2,
	            labelpadding = 5,
	            ticksvisible = false,
	        )
	    )
	
	    # Create figure
	    fig = Makie.Figure(size = (510, 410))
	    # Left panel
	    lp = fig[1, 1] = GridLayout()
	    # Right panel
	    rp = fig[1, 2] = GridLayout()
	
	    #-------------- Left panel --------------#
	    #--------------- Top plot ---------------#
	    ax_l = Makie.Axis3(lp[1, 1],
	        xlabel = L"        frequency,\n         $f$ (Hz)",
	        ylabel = L"flow rate,     \n         $\dot{Q}$ (l/min)               ",
	        zlabel = L"transmission, $T~(-)$",
	        ylabeloffset = 1.6 * fontsize,
	        alignmode = Mixed(top = Makie.Protrusion(0),bottom = Makie.Protrusion(9),
	        left = Makie.Protrusion(10),right = Makie.Protrusion(0)),)
	    # ax_l.yreversed = true
	    Makie.surface!(ax_l, f, s, T;
	        colormap = :linear_blue_5_95_c73_n256, color=T,
	        colorrange = [0.0; z_max],
	        shading = NoShading,
	        transparency=false)
	    Makie.lines!(ax_l, f[:,5], s[:,5],T[:,5];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_l, f[:,26], s[:,26],T[:,26];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_l, f[:,46], s[:,46],T[:,46];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    # Filled contour plot
	    levels = 0.0:0.5:z_max
	    cf = Makie.contourf!(ax_l, f, s, T,
	        colormap = :linear_blue_5_95_c73_n256,
	        levels = levels,
	        extendhigh = :auto,
	        transformation = (:xy, z_min),
	    )
	    # Contour lines with VALID label parameters
	    Makie.contour!(ax_l, f, s, T,
	        overdraw=true,
	        color = :white,
	        linewidth = 1.0,
	        levels = levels,
	        labels = false,
	        labelfont = :regular,
	        labelsize = 10,
	        labelcolor = :white,
	        transformation = (:xy, z_min),
	    )
	    # Colorbar with validated attributes
	    cb = Makie.Colorbar(lp[1:2, 2], cf,
	        label = L"transmission, $T~(-)$",
	        vertical = true,
	        ticks = 0:0.5:z_max,
	    )
	    #--------------- Bottom plot ---------------#
	    ax_i_l = Makie.Axis3(lp[2, 1],
	        yticks = (9.5:0.25:10.5, ["9.5" "" "10.0" "" "10.5"]),
	        limits = ([x_min, x_max], [maximum(s_i[:,1]), minimum(s_i[:,end])], [z_min, z_max]),
	        alignmode = Mixed(top = Makie.Protrusion(0),bottom = Makie.Protrusion(18),
	        left = Makie.Protrusion(10),right = Makie.Protrusion(0)),
	    )
	    # ax_i_l.yreversed = true
	    Makie.surface!(ax_i_l, f_i, s_i, T_i;
	        colormap = :linear_blue_5_95_c73_n256, color=T_i,
	        colorrange = [0.0; z_max],
	        shading = NoShading,
	        transparency=false)
	    Makie.lines!(ax_i_l, f_i[:,5], s_i[:,5],T_i[:,5];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_i_l, f_i[:,26], s_i[:,26],T_i[:,26];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_i_l, f_i[:,46], s_i[:,46],T_i[:,46];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    # Filled contour plot
	    Makie.contourf!(ax_i_l, f_i, s_i, T_i,
	        colormap = :linear_blue_5_95_c73_n256,
	        levels = levels,
	        extendhigh = :auto,
	        transformation = (:xy, z_min),
	    )
	    # Contour lines with VALID label parameters
	    Makie.contour!(ax_i_l, f_i, s_i, T_i,
	        overdraw=true,
	        color = :white,
	        linewidth = 1.0,
	        levels = levels,
	        labels = false,
	        labelfont = :regular,
	        labelsize = 10,
	        labelcolor = :white,
	        transformation = (:xy, z_min),
	    )
	    # Left panel layout adjustments
	    Makie.colgap!(lp, 5)
	    Makie.rowgap!(lp, 1)
	    # Left panel labels
	    Makie.text!(lp[1,1], Point3f(0.07, 0.88, 0), text = "(a)", space = :relative, fontsize = 10, color = :black, align = (:left,:top))
	    Makie.text!(lp[2,1], Point3f(0.07, 0.88, 0), text = "(c)", space = :relative, fontsize = 10, color = :black, align = (:left,:top))
	
	    #-------------- Right panel --------------#
	    #--------------- Top plot ---------------#
	    ax_r = Makie.Axis3(rp[1, 1],
	        xlabel = L"        frequency,\n         $f$ (Hz)",
	        ylabel = L"flow rate,     \n         $\dot{Q}$ (l/min)               ",
	        zlabel = L"reflection, $R~(-)$",
	        ylabeloffset = 1.6 * fontsize,
	        alignmode = Mixed(top = Makie.Protrusion(0),bottom = Makie.Protrusion(9),
	        left = Makie.Protrusion(0),right = Makie.Protrusion(0)),)
	    # ax_r.yreversed = true
	    Makie.surface!(ax_r, f, s, R;
	        colormap = :linear_ternary_red_0_50_c52_n256, color=R,
	        colorrange = [0.0; z_max],
	        shading = NoShading,
	        transparency=false)
	    Makie.lines!(ax_r, f[:,5], s[:,5],R[:,5];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_r, f[:,26], s[:,26],R[:,26];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_r, f[:,46], s[:,46],R[:,46];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    # Filled contour plot
	    cf = Makie.contourf!(ax_r, f, s, R,
	        colormap = :linear_ternary_red_0_50_c52_n256,
	        levels = levels,
	        extendhigh = :auto,
	        transformation = (:xy, z_min),
	    )
	    # Contour lines with VALID label parameters
	    Makie.contour!(ax_r, f, s, R,
	        overdraw=true,
	        color = :white,
	        linewidth = 1.0,
	        levels = levels,
	        labels = false,
	        labelfont = :regular,
	        labelsize = 10,
	        labelcolor = :white,
	        transformation = (:xy, z_min),
	    )
	    # Colorbar with validated attributes
	    cb = Makie.Colorbar(rp[1:2, 2], cf,
	        label = L"reflection, $R~(-)$",
	        vertical = true,
	        ticks = 0:0.5:z_max,
	    )
	    #--------------- Bottom plot ---------------#
	    ax_i_r = Makie.Axis3(rp[2, 1],
	        zlabel = L"reflection, $R~(-)$",
	        yticks = (9.5:0.25:10.5, ["9.5" "" "10.0" "" "10.5"]),
	        limits = ([x_min, x_max], [maximum(s_i[:,1]), minimum(s_i[:,end])], [z_min, z_max]),
	        alignmode = Mixed(top = Makie.Protrusion(0),bottom = Makie.Protrusion(18),
	        left = Makie.Protrusion(0),right = Makie.Protrusion(0)),
	    )
	    # ax_i_r.yreversed = true
	    Makie.surface!(ax_i_r, f_i, s_i, R_i;
	        colormap = :linear_ternary_red_0_50_c52_n256, color=R_i,
	        colorrange = [0.0; z_max],
	        shading = NoShading,
	        transparency=false)
	    Makie.lines!(ax_i_r, f_i[:,5], s_i[:,5],R_i[:,5];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_i_r, f_i[:,26], s_i[:,26],R_i[:,26];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    Makie.lines!(ax_i_r, f_i[:,46], s_i[:,46],R_i[:,46];
	        overdraw = true,
	        color = :white,
	        linewidth = 1,)
	    # Filled contour plot
	    Makie.contourf!(ax_i_r, f_i, s_i, R_i,
	        colormap = :linear_ternary_red_0_50_c52_n256,
	        levels = levels,
	        extendhigh = :auto,
	        transformation = (:xy, z_min),
	    )
	    # Contour lines with VALID label parameters
	    Makie.contour!(ax_i_r, f_i, s_i, R_i,
	        overdraw=true,
	        color = :white,
	        linewidth = 1.0,
	        levels = levels,
	        labels = false,
	        labelfont = :regular,
	        labelsize = 10,
	        labelcolor = :white,
	        transformation = (:xy, z_min),
	    )
	    # Left panel layout adjustments
	    Makie.colgap!(rp, 5)
	    Makie.rowgap!(rp, 1)
	    # Left panel labels
	    Makie.text!(rp[1,1], Point3f(0.07, 0.88, 0), text = "(b)", space = :relative, fontsize = 10, color = :black, align = (:left,:top))
	    Makie.text!(rp[2,1], Point3f(0.07, 0.88, 0), text = "(d)", space = :relative, fontsize = 10, color = :black, align = (:left,:top))
	
	    # Panel layout adjustments
	    Makie.colgap!(fig.layout, 0)
	
	    # Reset theme to prevent side effects
	    Makie.set_theme!()
	    
	    return fig
	end
	
	function plot_analytical_solutions()
	    colormap = :linear_blue_5_95_c73_n256
	    lcolor = :black
	    fontsize = 50
	    lw0 = 5
	    lw1 = 4
	    lw2 = 2
	    lw3 = 1
	    x_min = -0.8
	    x_max = 0.8
	    y_min = 0.0
	    y_max = 0.58
	    z_min = 0.0
	    z_max = 1.5
	
	    F_SN_1(δ) = sqrt(-11/3-δ^2+                                 # Analytic expresion for
	        4/3*sqrt(31+27*δ^2)*cos(1/3*                            # the lower saddle-node
	        acos(-(27*(-64+27*(67/27+δ^2)^2))/                      # branch
	        (16*(31+27*δ^2)^(3/2)))-2/3*pi)                         #
	    )                                                           #
	
	    F_SN_2(δ) = sqrt(-11/3-δ^2+                                 # Analytic expression for
	        4/3*sqrt(31+27*δ^2)*cos(1/3*                            # the upper saddle-node
	        acos(-(27*(-64+27*(67/27+δ^2)^2))/                      # branch
	        (16*(31+27*δ^2)^(3/2))))                                #
	    )
	
	    F_NS(δ) = sqrt((sqrt(2)-1)*(δ^2+(sqrt(2)-1)^2)              # Analytic expression for
	    )                                                           # the Andronov-Hopf branch
	
	    F(δ,A) = sqrt(((1-A^2)/(1+A^2))^2+δ^2)*A                    # Relation between F, δ and A
	
	    N_d = 500;
	    N_A = 500;
	    δ_v = LinRange(x_min,x_max,N_d);
	    A_v = LinRange(z_min+1e-3,z_max,N_A);
	    δ_m = [δ for δ∈δ_v, A∈A_v];
	    A_m = [A for δ∈δ_v, A∈A_v];
	    F_m = [F(δ,A) for δ∈δ_v, A∈A_v];
	    C_m_v = [atan((1-A^2)/(1+A^2)*A/F_m[i,j],δ*A/F_m[i,j]) for (i,δ)∈enumerate(δ_v), (j,A)∈enumerate(A_v)]
	    C_m_s = [(-1.0)^all((real.(eigen(
	                            [(1-A^2)/(1+A^2)-(2*A/(1+A^2))^2      -sqrt(δ^2)*A
	                                    sqrt(δ^2)/A                  (1-A^2)/(1+A^2)]
	                                                ).values)) .< 0) for δ∈δ_v, A∈A_v];
	    C_m_1 = copy(C_m_v);
	    C_m_2 = copy(C_m_v);
	    C_m_1[C_m_s .> 0] .= NaN;
	    C_m_2[C_m_s .< 0] .= NaN;
	
	    set_theme!(
	        theme_latexfonts(),
	        fontsize = fontsize,
	        Axis3 = (
	            xlabel = L"     $\delta$",
	            ylabel = L"$\mathcal{S}$    ",
	            zlabel = L"|a|",
	            xlabelsize = fontsize,
	            ylabelsize = fontsize,
	            zlabelsize = fontsize,
	            xlabelcolor = :black,
	            ylabelcolor = :black,
	            zlabelcolor = :black,
	            xticklabelsize = fontsize,
	            yticklabelsize = fontsize,
	            zticklabelsize = fontsize,
	            xticklabelcolor = :black,
	            yticklabelcolor = :black,
	            zticklabelcolor = :black,
	            xlabeloffset = 2.0 * fontsize,
	            ylabeloffset = 1.5 * fontsize,
	            zlabeloffset = 2.0 * fontsize,
	            xreversed = false,
	            yreversed = false,
	            xspinewidth = lw3,
	            yspinewidth = lw3,
	            zspinewidth = lw3,
	            limits = ([x_min, x_max], [y_min, y_max], [z_min, z_max]),
	            aspect = (1.0, 1.0, 1.0),
	            azimuth = pi / 180 * 210,
	            elevation = pi / 180 * 22,
	            width = 900,
	            height = 900,
	            alignmode = Mixed(top = Makie.Protrusion(0),right = Makie.Protrusion(50)),
	        ),
	        Colorbar = (
	            label = L"\varphi",
	            labelsize = fontsize,
	            ticklabelsize = fontsize,
	            ticklabelcolor = :black,
	            labelcolor = :black,
	            ticks = ([-pi;0;pi],[L"-\pi";L"0";L"\pi"]),
	            limits = (-pi, pi),
	            width = 20,
	            height = Relative(1),
	            tickalign=0,
	            ticklabelpad = 2,
	            labelpadding = -30,
	            alignmode = Mixed(right = Makie.Protrusion(10)),
	        )
	    )
	
	    fig = Figure(size = (1230,1000))
	    # fig.scene.lights = [DirectionalLight(RGBf(1, 1, 1), Vec3f(1, 0, 0))]
	    axis = Axis3(fig[1,1])
	    
	    A_surf = Makie.surface!(axis,δ_m, A_m, F_m;
	        colormap=colormap, colorrange=(-pi, pi), color=C_m_1,
	        # shininess=100,
	        shading = NoShading,
	        transparency=false)
	    Makie.rotate!(A_surf, Quaternion(1/sqrt(2),0,0,1/sqrt(2))*Quaternion(0,1,0,0))
	    A_surf_unstable = Makie.surface!(axis,δ_m, A_m, F_m;
	        colormap=:grays, color=-C_m_2,
	        # shininess=100,
	        shading = NoShading,
	        transparency=false)
	    Makie.rotate!(A_surf_unstable, Quaternion(1/sqrt(2),0,0,1/sqrt(2))*Quaternion(0,1,0,0))
	    # Spines
	    Makie.lines!(x_max*[1;1],
	            [y_min;y_max],
	            [0;0],
	            overdraw=true,
	            color = :white,
	            linestyle=:solid,
	            linewidth = lw3)
	    Makie.lines!([0.03;x_max],
	            y_max*[1;1],
	            [0;0],
	            overdraw=true,
	            color = :white,
	            linestyle=:solid,
	            linewidth = lw3)
	    Makie.lines!(x_max*[1;1],
	            y_max*[1;1],
	            [0;1.07],
	            overdraw=true,
	            color = :white,
	            linestyle=:solid,
	            linewidth = lw3)
	    #
	    A_transmission = LinRange(1.0305,1.5,100)
	    F_transmission = [abs((1-A_transmission[i]^2)/(1+A_transmission[i]^2))*A_transmission[i] for i∈eachindex(A_transmission)]
	    δ_transmission = [x_max for i∈eachindex(A_transmission)]
	    κ = 0.389
	    ϰ = 0.027
	    μ = 0.233
	    Transmission = [(ϰ*A_transmission[i])/(F_transmission[i]*μ/κ) for i∈eachindex(A_transmission)]
	    Makie.lines!(δ_transmission,
	            F_transmission,
	            Transmission,
	            overdraw=false,
	            color = Makie.RGB(0.0,0.5,1.0),    #<===============================
	            linewidth = lw0)
	    #
	    δ_tp1 = LinRange(-sqrt(5/27)+1e-5,sqrt(5/27)-1e-5,500)
	    F_tp1 = F_SN_1.(δ_tp1)
	    A_tp1 = [sqrt((1-F_tp1[i]^4-δ_tp1[i]^4-2*F_tp1[i]^2*(3+δ_tp1[i]^2))/
	            (1+F_tp1[i]^4-14*δ_tp1[i]^2+δ_tp1[i]^4+2*F_tp1[i]^2*(5+δ_tp1[i]^2))) 
	            for i∈eachindex(δ_tp1)]
	
	    Makie.lines!(δ_tp1[256:500],
	            F_tp1[256:500],
	            A_tp1[256:500],
	            overdraw=true,
	            color = :white,    #<===============================
	            linewidth = lw0)
	
	    Makie.lines!(δ_tp1[1:246],
	            F_tp1[1:246],
	            A_tp1[1:246],
	            overdraw=true,
	            color = :black,    #<===============================
	            linewidth = lw0)
	    Makie.lines!(-[y_min;y_max],
	            [y_min;y_max],
	            [1.0;1.0],
	            overdraw=true,
	            color = :red,
	            linestyle = :dot,
	            linewidth = lw1)
	    Makie.lines!([0;0],
	            [y_min;y_max],
	            [1.0;1.5],
	            overdraw=true,
	            color = :red,
	            linestyle = :dot,
	            linewidth = lw1)
	
	    Makie.lines!(δ_tp1,
	            F_tp1,
	            zeros(length(δ_tp1)),
	            overdraw=true,
	            color = :white,
	            linewidth = lw1)
	    if lcolor==:black
	        Makie.lines!(δ_tp1[1:100],
	            F_tp1[1:100],
	            zeros(100,),
	            overdraw=false,
	            color = :black,
	            linewidth = lw1)
	        Makie.lines!(δ_tp1[1:10],
	            F_tp1[1:10],
	            zeros(length(δ_tp1[1:10])),
	            overdraw=true,
	            color = :black,
	            linewidth = lw1)
	    end
	    #
	    δ_tp2 = LinRange(-sqrt(5/27)+1e-5,sqrt(5/27)-1e-5,100)
	    F_tp2 = F_SN_2.(δ_tp2)
	    A_tp2 = [sqrt((1-F_tp2[i]^4-δ_tp2[i]^4-2*F_tp2[i]^2*(3+δ_tp2[i]^2))/
	            (1+F_tp2[i]^4-14*δ_tp2[i]^2+δ_tp2[i]^4+2*F_tp2[i]^2*(5+δ_tp2[i]^2))) 
	            for i∈eachindex(δ_tp2)]
	    
	    Makie.lines!(δ_tp2[1:75],
	            F_tp2[1:75],
	            A_tp2[1:75],
	            overdraw=true,
	            color = :black,    #<===============================
	            linewidth = lw0)
	
	    Makie.lines!(δ_tp2[76:100],
	            F_tp2[76:100],
	            A_tp2[76:100],
	            overdraw=true,
	            color = :white,    #<===============================
	            linewidth = lw0)
	
	    Makie.lines!(δ_tp2,
	            F_tp2,
	            zeros(length(δ_tp2)),
	            overdraw=true,
	            color = :white,
	            linewidth = lw1)
	    if lcolor==:black
	        Makie.lines!(δ_tp2,
	            F_tp2,
	            zeros(length(δ_tp2)),
	            overdraw=false,
	            color = :black,
	            linewidth = lw1)
	        Makie.lines!(δ_tp2[1:10],
	            F_tp2[1:10],
	            zeros(length(δ_tp2[1:10])),
	            overdraw=true,
	            color = :black,
	            linewidth = lw1)
	    end
	    #
	    δ_tp3 = LinRange((sqrt(2)-1),0.8,100)
	    F_tp3 = F_NS.(δ_tp3)
	    A_tp3 = sqrt((sqrt(2)-1)) .* ones(length(δ_tp3))
	
	    Makie.lines!(δ_tp3,
	            F_tp3,
	            A_tp3,
	            overdraw=true,
	            color = :white,
	            linestyle=:dash,
	            linewidth = lw0)
	
	    Makie.lines!(δ_tp3,
	            F_tp3,
	            zeros(length(δ_tp3)),
	            overdraw=true,
	            color = :white,
	            linestyle=:dash,
	            linewidth = lw1)
	
	    Makie.lines!(-δ_tp3,
	            F_tp3,
	            A_tp3,
	            overdraw=true,
	            color = :black,    #<===============================
	            linestyle=:dash,
	            linewidth = lw0)
	    if lcolor==:black
	        Makie.lines!(-δ_tp3,
	            F_tp3,
	            zeros(length(δ_tp3)),
	            overdraw=true,
	            color = :black,
	            linestyle=:dash,
	            linewidth = lw1)
	    else
	        Makie.lines!(-δ_tp3,
	            F_tp3,
	            zeros(length(δ_tp3)),
	            overdraw=true,
	            color = :white,
	            linestyle=:dash,
	            linewidth = lw1)
	    end
	    #
	    Makie.lines!([0;0],
	            [0;0],
	            [0;1.00],
	            overdraw=true,
	            color = :black,
	            linestyle=:dash,
	            linewidth = lw2)
	    # Region of experiment
	    Makie.surface!([(1-1.005^2)/(μ*1.005) (1-1.005^2)/(μ*1.005); x_max x_max],
	        ϰ*κ/μ*ones(2,2),
	        [0 1; 0 1];
	        colorrange = (-1,0),
	        highclip=(:gray, 0.3),
	        overdraw = true,
	        transparency=true)
	    Makie.lines!((1-1.005^2)/(μ*1.005)*[1;1],
	            [1;1]*ϰ*κ/μ,
	            [0.0;1.0],
	            overdraw=true,
	            color = :black,
	            linestyle=:dash,
	            linewidth = lw2)
	    Makie.lines!((1-0.995^2)/(μ*0.995)*[1;1],
	            [1;1]*ϰ*κ/μ,
	            [0.0;1.0],
	            overdraw=true,
	            color = :black,
	            linestyle=:dash,
	            linewidth = lw2)
	    Makie.lines!(x_max*[1;1],
	            [1;1]*ϰ*κ/μ,
	            [0.0;1.0],
	            overdraw=true,
	            color = :black,
	            linestyle=:dash,
	            linewidth = lw2)
	    Makie.lines!([(1-1.005^2)/(μ*1.005);x_max],
	            [1;1]*ϰ*κ/μ,
	            [1.0;1.0],
	            overdraw=true,
	            color = :black,
	            linestyle=:dash,
	            linewidth = lw2)
	    Makie.lines!([(1-1.005^2)/(μ*1.005);x_max],
	            [1;1]*ϰ*κ/μ,
	            [0.0;0.0],
	            overdraw=true,
	            color = :black,
	            linestyle=:dash,
	            linewidth = lw2)
	    #
	    Makie.lines!([(sqrt(2)-1);(sqrt(2)-1)],
	            [sqrt(2*(sqrt(2)-1)^3);sqrt(2*(sqrt(2)-1)^3)],
	            [0;sqrt(sqrt(2)-1)],
	            overdraw=true,
	            color = :white,
	            linestyle=:dash,
	            linewidth = lw2)
	    Makie.lines!([-(sqrt(2)-1);-(sqrt(2)-1)],
	            [sqrt(2*(sqrt(2)-1)^3);sqrt(2*(sqrt(2)-1)^3)],
	            [0;sqrt(sqrt(2)-1)],
	            overdraw=true,
	            color = :white,
	            linestyle=:dash,
	            linewidth = lw2)
	    if lcolor==:black
	        Makie.lines!([-(sqrt(2)-1);-(sqrt(2)-1)],
	            [sqrt(2*(sqrt(2)-1)^3);sqrt(2*(sqrt(2)-1)^3)],
	            [0;0.11],
	            overdraw=true,
	            color = :black,
	            linestyle=:dash,
	            linewidth = lw2)
	    end
	    Makie.lines!([sqrt(5/27);sqrt(5/27)],
	            [sqrt(4/27);sqrt(4/27)],
	            [0;sqrt(2)/2],
	            overdraw=true,
	            color = :white,
	            linestyle=:dash,
	            linewidth = lw2)
	    Makie.lines!([-sqrt(5/27);-sqrt(5/27)],
	            [sqrt(4/27);sqrt(4/27)],
	            [0;sqrt(2)/2],
	            overdraw=true,
	            color = :white,
	            linestyle=:dash,
	            linewidth = lw2)
	    if lcolor==:black
	        Makie.lines!([-sqrt(5/27);-sqrt(5/27)],
	            [sqrt(4/27);sqrt(4/27)],
	            [0;0.13],
	            overdraw=true,
	            color = :black,
	            linestyle=:dash,
	            linewidth = lw2)
	    end
	    #
	    BT_p_1 = Makie.meshscatter!(0,0,0,
	            overdraw=true,
	            color=Makie.RGB(0.8,0.8,0.8),
	            marker=:Sphere,
	            markersize = 0.016)
	    Makie.scale!(BT_p_1, (x_max-x_min),(y_max-y_min),(z_max-z_min))
	    Makie.translate!(BT_p_1,
	            Vec3f((sqrt(2)-1),
	            sqrt(2*(sqrt(2)-1)^3),
	            sqrt(sqrt(2)-1)))
	    BT_c_1 = Makie.surface!([r*cos(t) for r∈LinRange(0,1.5e-2,100), t∈LinRange(-pi,pi,100)],
	            [r*sin(t) for r∈LinRange(0,1.5e-2,100), t∈LinRange(-pi,pi,100)],
	            zeros(100,100),
	            overdraw=true,
	            color = [Makie.RGB(0.8,0.8,0.8) for r∈1:100, t∈1:100])
	    Makie.scale!(BT_c_1, (x_max-x_min),(y_max-y_min),(z_max-z_min))
	    Makie.translate!(BT_c_1,
	            Vec3f((sqrt(2)-1),
	            sqrt(2*(sqrt(2)-1)^3),
	            0))
	    #
	    BT_p_2 = Makie.meshscatter!(0,0,0,
	            overdraw=true,
	            color=Makie.RGB(0.8,0.8,0.8),
	            marker=:Sphere,
	            markersize = 0.016)
	    Makie.scale!(BT_p_2, (x_max-x_min),(y_max-y_min),(z_max-z_min))
	    Makie.translate!(BT_p_2,
	            Vec3f(-(sqrt(2)-1),
	            sqrt(2*(sqrt(2)-1)^3),
	            sqrt(sqrt(2)-1)))
	    BT_c_2 = Makie.surface!([r*cos(t) for r∈LinRange(0,1.5e-2,100), t∈LinRange(-pi,pi,100)],
	            [r*sin(t) for r∈LinRange(0,1.5e-2,100), t∈LinRange(-pi,pi,100)],
	            zeros(100,100),
	            overdraw=true,
	            color = [Makie.RGB(0.8,0.8,0.8) for r∈1:100, t∈1:100])
	    Makie.scale!(BT_c_2, (x_max-x_min),(y_max-y_min),(z_max-z_min))
	    Makie.translate!(BT_c_2,
	            Vec3f(-(sqrt(2)-1),
	            sqrt(2*(sqrt(2)-1)^3),
	            0))
	    #
	    sq = Rect3(
	            Point3f((x_min-x_max)/2,(y_min-y_max)/2,0),
	            Vec3f((x_max-x_min),(y_max-y_min),0)
	            )
	    CU_p_1 = Makie.meshscatter!(0,0,0,
	            overdraw=true,
	            color=Makie.RGB(0.5,0.5,0.5),
	            marker=Rect3f(Vec3f(-0.5), Vec3f(1)),
	            markersize = 0.025)
	    Makie.scale!(CU_p_1, (x_max-x_min),(y_max-y_min),(z_max-z_min))
	    Makie.rotate!(CU_p_1, Quaternion(1/sqrt(2),0,0,1/sqrt(2))*Quaternion(0,1,0,0))
	    Makie.translate!(CU_p_1,
	            Vec3f(sqrt(5/27),
	            sqrt(4/27),
	            sqrt(2)/2))
	    Makie.meshscatter!([sqrt(5/27)],
	            [sqrt(4/27)],
	            [0],
	            overdraw=true,
	            color=Makie.RGB(0.5,0.5,0.5),
	            marker=sq,
	            markersize = 0.025)
	    #
	    CU_p_2 = Makie.meshscatter!(0,0,0,
	            overdraw=true,
	            color=Makie.RGB(0.5,0.5,0.5),
	            marker=Rect3f(Vec3f(-0.5), Vec3f(1)),
	            markersize = 0.025)
	    Makie.scale!(CU_p_2, (x_max-x_min),(y_max-y_min),(z_max-z_min))
	    Makie.rotate!(CU_p_2, Quaternion(1/sqrt(2),0,0,1/sqrt(2))*Quaternion(0,1,0,0))
	    Makie.translate!(CU_p_2,
	            Vec3f(-sqrt(5/27),
	            sqrt(4/27),
	            sqrt(2)/2))
	    Makie.meshscatter!(-[sqrt(5/27)],
	            [sqrt(4/27)],
	            [0],
	            overdraw=true,
	            color=Makie.RGB(0.5,0.5,0.5),
	            marker=sq,
	            markersize = 0.025)
	    #
	
	    Colorbar(fig[1,2], A_surf)
	    Makie.text!(fig[1,1], Point3f(0.94, 0.94, 0), text = "transmission", rotation = -pi/15, space = :relative, color = Makie.RGB(0.0,0.5,1.0), align = (:right,:top))
	    Makie.text!(fig[1,1], Point3f(0.84, 0.68, 0), text = "exp.", rotation = pi/5.5, space = :relative, color = :black, align = (:right,:top))
	    return fig
	end
	
	function plot_spectrum(f_vec, f_sp_exp, sp_frmap_exp)
	    # Data extraction
	    f = f_vec[1:58]
	    a = f_sp_exp[Int64(minimum(f)*8):Int64(maximum(f)*8)]
	    z = sp_frmap_exp[Int64(minimum(f)*8):Int64(maximum(f)*8),1:58]'
	
	    # Set theme with font specifications and labelpadding
	    CairoMakie.set_theme!(
	        theme_latexfonts(),
	        fontsize = 10,
	        Axis = (
	            xlabel = L"incident frequency, $f$ (Hz)",
	            ylabel = L"spectral frequency, $f_f$ (Hz)",
	            limits = (extrema(f), extrema(a)),
	            xlabelsize = 10,
	            ylabelsize = 10,
	            xticklabelsize = 10,
	            yticklabelsize = 10,
	            xlabelpadding = 2,
	            ylabelpadding = 5,
	            xticklabelpad = 1,
	            yticklabelpad = 2,
	            xtickwidth = 1,
	            ytickwidth = 1,
	            xticksvisible = false,
	            yticksvisible = false,
	            width = 170,
	            height = 170,
	            # alignmode = Mixed(top = Makie.Protrusion(0)),
	        ),
	        Colorbar = (
	            labelsize = 10,
	            ticklabelsize = 10,
	            width = 8,
	            height = Relative(1.0),
	            tickwidth = 1,
	            ticklabelpad = 2,
	            labelpadding = 5,
	            ticksvisible = false,
	        )
	    )
	
	    leftarrow = CairoMakie.Polygon(Point2f[(0, 0), (1, 0.25), (1, -0.25)])
	    rightarrow = CairoMakie.Polygon(Point2f[(0, 0), (-1, 0.25), (-1, -0.25)])
	
	    # Create figure with precise 250pt dimensions
	    fig = CairoMakie.Figure(size = (246, 400))
	    # Top panel
	    tp = fig[1, 1] = GridLayout()
	    # Bottom panel
	    bp = fig[2, 1] = GridLayout()
	
	    #--------------- Top panel ---------------#
	    # Main axis with tight data limits
	    ax = CairoMakie.Axis(tp[1, 1])
	
	    # Filled contour plot
	    # levels = [0.0:0.2:0.6; 1.0:0.1:1.3; 1.4:0.2:2.3]
	    cf = CairoMakie.heatmap!(ax, f, a, z,
	        colormap = :grays,
	        colorrange = (0,200),
	        colorscale = identity,
	    )
	    CairoMakie.lines!(ax,1120*[1;1],[a[1];a[end]],
	        linestyle = (:dot,4),
	        color = Makie.RGB(1.0,0.8,0.0),
	        linewidth=1,
	    )
	    CairoMakie.lines!(ax,1130*[1;1],[a[1];a[end]],
	        linestyle = (:dot,4),
	        color = Makie.RGB(1.0,0.8,0.0),
	        linewidth=1,
	    )
	    CairoMakie.lines!(ax,1140*[1;1],[a[1];a[end]],
	        linestyle = (:dot,4),
	        color = Makie.RGB(1.0,0.8,0.0),
	        linewidth=1,
	    )
	    CairoMakie.lines!(ax,[f[1];f[end]],1133*[1;1],
	        linestyle = (:dashdot,8),
	        color = Makie.RGB(1.0,0.8,0.0),
	        linewidth=1,
	    )
	    # Colorbar with validated attributes
	    CairoMakie.Colorbar(tp[1, 2], cf,
	        label = L"spectral amplitude, $\mathcal{F}\{|a_p|\}$ (Pa)",
	        vertical = true,
	        ticks = ([0;100;200],["0";"1";"2"]),
	    )
	    # Layout adjustments
	    CairoMakie.colgap!(tp, 5)
	
	    #-------------- Bottom panel --------------#
	    #--------------- Left plot ----------------#
	    ax_2_1 = CairoMakie.Axis(bp[1, 1],
	        xlabel = "",
	        ylabel = L"spectral frequency, $f_f$ (Hz)",
	        xticks = (0:50:200,["0";"";"1";"";"2"]),
	        yminorgridvisible = true,
	        limits = ((-7,200), extrema(a)),
	        width  = 55,
	        height = 170,
	        alignmode = Mixed(left = Makie.Protrusion(0),right = Makie.Protrusion(0)),
	    )
	    CairoMakie.lines!(ax_2_1,z[5,:],a,
	        linestyle = :solid,
	        color = :black,
	        linewidth=2,
	    )
	    #-------------- Center plot ---------------#
	    ax_2_2 = CairoMakie.Axis(bp[1, 2],
	        xlabel = L"spectral amplitude, $\mathcal{F}\{|a_p|\}$ (Pa)",
	        xticks = (0:50:200,["0";"";"1";"";"2"]),
	        yminorgridvisible = true,
	        limits = ((-7,200), extrema(a)),
	        width  = 55,
	        height = 170,
	        alignmode = Mixed(left = Makie.Protrusion(0),right = Makie.Protrusion(0)),
	    )
	    hideydecorations!(ax_2_2, grid=false, minorgrid=false)
	    CairoMakie.lines!(ax_2_2,z[25,:],a,
	        linestyle = :solid,
	        color = :black,
	        linewidth=2,
	    )
	    #--------------- Right plot ---------------#
	    ax_2_3 = CairoMakie.Axis(bp[1, 3],
	        xlabel = "",
	        xticks = (0:50:200,["0";"";"1";"";"2"]),
	        yminorgridvisible = true,
	        limits = ((-7,200), extrema(a)),
	        width  = 55,
	        height = 170,
	        alignmode = Mixed(left = Makie.Protrusion(0),right = Makie.Protrusion(0)),
	    )
	    hideydecorations!(ax_2_3, grid=false, minorgrid=false)
	    CairoMakie.lines!(ax_2_3,z[45,:],a,
	        linestyle = :solid,
	        color = :black,
	        linewidth=2,
	    )
	    # Layout adjustments
	    CairoMakie.colgap!(bp, 9)
	
	    # Final layout adjustments
	    CairoMakie.rowgap!(fig.layout, 5)
	
	    # Labels
	    Makie.text!(fig.scene, Point3f(1.0, 0.52, 0), text = L"\times10^2", space = :relative, color = :black, align = (:right,:bottom))
	    Makie.text!(fig.scene, Point3f(1.0, 0.01, 0), text = L"\times10^2", space = :relative, color = :black, align = (:right,:bottom))
	    Makie.text!(fig.scene, Point3f(0.0, 1.0, 0), text = "(a)", space = :relative, color = :black, align = (:left,:top))
	
	    Makie.text!(ax, Point3f(0.1, 0.99, 0), text = "(b)", space = :relative, color = :white, align = (:left,:top))
	    Makie.text!(ax, Point3f(0.45, 0.99, 0), text = "(c)", space = :relative, color = :white, align = (:left,:top))
	    Makie.text!(ax, Point3f(0.8, 0.99, 0), text = "(d)", space = :relative, color = :white, align = (:left,:top))
	    CairoMakie.lines!(ax,[f_vec[18]*1.0005; 0.9995*f_vec[41]],1120*ones(2,),
	        linewidth=1, linestyle=:solid, color=:white, label=:none)
	    CairoMakie.scatter!(ax, f_vec[18], 1120,
	        marker=leftarrow, markersize=8, color=:white)
	    CairoMakie.scatter!(ax, f_vec[41], 1120,
	        marker=rightarrow, markersize=8, color=:white)
	    CairoMakie.text!(ax, (f_vec[18]+f_vec[41])/2, 1121,
	        text = "synchronization", color = :white, align = (:center,:bottom))
	
	    Makie.text!(ax_2_1, Point3f(0.5, 0.99, 0), text = "(b)", space = :relative, color = :black, align = (:center,:top))
	    Makie.text!(ax_2_2, Point3f(0.5, 0.99, 0), text = "(c)", space = :relative, color = :black, align = (:center,:top))
	    Makie.text!(ax_2_3, Point3f(0.5, 0.99, 0), text = "(d)", space = :relative, color = :black, align = (:center,:top))
	
	    # Reset theme to prevent side effects
	    CairoMakie.set_theme!()
	    
	    return fig
	end
	
	function plot_harmonics(f_sp_exp, sp_frmap_exp)
	    # Data extraction
	    x = f_sp_exp[Int64(800*8):Int64(3800*8)]
	    y = sp_frmap_exp[Int64(800*8):Int64(3800*8),25]
	
	    # Set theme with font specifications and labelpadding
	    CairoMakie.set_theme!(
	        theme_latexfonts(),
	        fontsize = 10,
	        Axis = (
	            xlabel = L"spectral frequency, $f_f$ (Hz)",
	            ylabel = L"spectral amplitude,\n$\mathcal{F}\{|a_p|\}$ (Pa)",
	            xticks = ([1130;2260;3390],[L"f";L"2f";L"3f"]),
	            yticks = ([1e-4;1e-3;1e-2;1e-1;1e0;1e1;1e2],[L"10^{-4}";"";L"10^{-2}";"";L"10^{0}";"";L"10^{2}"]),
	            yscale = log10,
	            limits = (extrema(x), (1e-4,300)),
	            xlabelsize = 10,
	            ylabelsize = 10,
	            xticklabelsize = 10,
	            yticklabelsize = 10,
	            xlabelpadding = 2,
	            ylabelpadding = 5,
	            xticklabelpad = 1,
	            yticklabelpad = 2,
	            xtickwidth = 1,
	            ytickwidth = 1,
	            xticksvisible = false,
	            yticksvisible = false,
	            xminorgridvisible = true,
	            width = 190,
	            height = 80,
	            # alignmode = Mixed(top = Makie.Protrusion(0)),
	        ),
	    )
	
	    # Create figure with precise 250pt dimensions
	    fig = CairoMakie.Figure(size = (246, 110))
	
	    ax = CairoMakie.Axis(fig[1, 1])
	
	    CairoMakie.lines!(ax,x,y,
	        linestyle = (:solid,1),
	        color = :black,
	        linewidth=2,
	    )
	
	    return fig
	end
end;

# ╔═╡ 30995100-5ff2-4fda-af76-e902c03779d5
md"# Load Data"

# ╔═╡ b9e0edd7-09c6-4b3c-b49e-ce32e9ab743e
md"# Scale Figures to Width"

# ╔═╡ 336d248b-1a39-415c-b585-91188c364931
html"""
<style>
    /* This targets images, svgs, and the interactive canvases Makie uses */
    pluto-output img, 
    pluto-output svg, 
    pluto-output canvas { 
        width: 100% !important; 
        height: auto !important; 
        max-width: none !important;
    }
</style>
"""

# ╔═╡ 4cf70adf-3fca-43ba-bce3-78982464577b
md"# Introduction Sketch"

# ╔═╡ 0e983524-b668-4138-8622-b881db9262c5
#------------------------------- Introduction Sketch -------------------------------#
begin
	CairoMakie.activate!(type = "svg")
	Figure_1 = plot_sketch()
end

# ╔═╡ fd198a0f-eff1-4f91-97fd-a00bff050176
md"# Experimental Data vs. Model"

# ╔═╡ d5472e0c-a9bb-4381-ac52-f9bf49648535
#--------------------------- Experimental Data vs. Model ---------------------------#
begin
	CairoMakie.activate!(type = "svg")
	Figure_3 = plot_scattering(f_vec,
	    abs.(R_noflow_thy),abs.(T_noflow_thy),abs.(R_noflow_exp),abs.(T_noflow_exp),
	    abs.(R_low_s_thy),abs.(T_low_s_thy),abs.(R_high_s_thy),abs.(T_high_s_thy),
	    abs.(R_low_s_exp),abs.(T_low_s_exp),abs.(R_high_s_exp),abs.(T_high_s_exp),
	    abs.(R_low_fl_thy),abs.(T_low_fl_thy),abs.(R_high_fl_thy),abs.(T_high_fl_thy),
	    abs.(R_low_fl_exp),abs.(T_low_fl_exp),abs.(R_high_fl_exp),abs.(T_high_fl_exp),
	    abs.(R_noflow_thy_i),abs.(T_noflow_thy_i),abs.(R_noflow_exp_i),abs.(T_noflow_exp_i),
	    abs.(R_low_s_thy_i),abs.(T_low_s_thy_i),abs.(R_high_s_thy_i),abs.(T_high_s_thy_i),
	    abs.(R_low_s_exp_i),abs.(T_low_s_exp_i),abs.(R_high_s_exp_i),abs.(T_high_s_exp_i),
	    abs.(R_low_fl_thy_i),abs.(T_low_fl_thy_i),abs.(R_high_fl_thy_i),abs.(T_high_fl_thy_i),
	    abs.(R_low_fl_exp_i),abs.(T_low_fl_exp_i),abs.(R_high_fl_exp_i),abs.(T_high_fl_exp_i)
	)
end

# ╔═╡ b9a75ff3-799e-4f6c-b450-938e9d6f1b7c
md"# Experimental Data - Amplitude Sweep"

# ╔═╡ a893f836-a826-4aa0-ae7c-c4bb133ae3d3
#----------------------- Experimental Data - Amplitude Sweep -----------------------#
begin
	GLMakie.activate!()
	Figure_4 = plot_scattering_amplitude_sweep(f_vec,
	    abs.(s_smap_exp),abs.(T_smap_exp),abs.(R_smap_exp),
	    abs.(s_smap_exp_i),abs.(T_smap_exp_i),abs.(R_smap_exp_i)
	)
end

# ╔═╡ 20b4b195-a092-4fd3-a70f-3234314b4bcc
md"# Experimental Data - Flow Sweep"

# ╔═╡ ac43af83-d806-4d51-83ce-994042c0268b
#-------------------------- Experimental Data - Flow Sweep -------------------------#
begin
	GLMakie.activate!()
	Figure_5 = plot_scattering_flow_sweep(f_vec,
	    fl_vec,abs.(T_flmap_exp),abs.(R_flmap_exp),
	    fl_vec_i,abs.(T_flmap_exp_i),abs.(R_flmap_exp_i)
	)
end

# ╔═╡ 9797eeae-0635-45c1-8bfb-63aa78247e31
md"# Theoretical Model - Analytical Solutions"

# ╔═╡ 076c5106-81d4-4888-b856-2ff670ae183f
#--------------------- Theoretical Model - Analytical Solutions --------------------#
begin
	GLMakie.activate!()
	Figure_6 = plot_analytical_solutions()
end

# ╔═╡ a96457ce-bc7a-4bdc-abdf-fdc4450ee248
md"# Synchronization Spectrum"

# ╔═╡ 6b8e2680-4c1e-4680-908d-06002062928b
#----------------------------- Synchronization Spectrum ----------------------------#
begin
	CairoMakie.activate!(type = "svg")
	Figure_A = plot_spectrum(f_vec, f_sp_exp, abs.(sp_frmap_exp))
end

# ╔═╡ f670bb05-ce91-4b7f-9012-816147ec6c12
md"# Spectrum with Higher Harmonics"

# ╔═╡ 232ae84f-d1dd-40c1-8369-4476a35e2b6a
#-------------------------- Spectrum with Higher Harmonics -------------------------#
begin
	CairoMakie.activate!(type = "svg")
	Figure_B = plot_harmonics(f_sp_exp, abs.(sp_frmap_exp))
end

# ╔═╡ Cell order:
# ╟─859f5806-6a8a-4580-b3ac-9a1ad6e940a9
# ╟─9ec6e938-34d1-11f1-1733-07e3aa9988d7
# ╟─fe40716f-691d-46c6-9c29-ad6fb75ae8a1
# ╟─05315f3e-cd3f-48e6-a7f7-528cc61fe00d
# ╟─30995100-5ff2-4fda-af76-e902c03779d5
# ╟─5145cf4c-35b2-467e-8128-a35ed5f2b6ab
# ╟─b9e0edd7-09c6-4b3c-b49e-ce32e9ab743e
# ╟─336d248b-1a39-415c-b585-91188c364931
# ╟─4cf70adf-3fca-43ba-bce3-78982464577b
# ╟─0e983524-b668-4138-8622-b881db9262c5
# ╟─fd198a0f-eff1-4f91-97fd-a00bff050176
# ╟─d5472e0c-a9bb-4381-ac52-f9bf49648535
# ╟─b9a75ff3-799e-4f6c-b450-938e9d6f1b7c
# ╟─a893f836-a826-4aa0-ae7c-c4bb133ae3d3
# ╟─20b4b195-a092-4fd3-a70f-3234314b4bcc
# ╟─ac43af83-d806-4d51-83ce-994042c0268b
# ╟─9797eeae-0635-45c1-8bfb-63aa78247e31
# ╟─076c5106-81d4-4888-b856-2ff670ae183f
# ╟─a96457ce-bc7a-4bdc-abdf-fdc4450ee248
# ╟─6b8e2680-4c1e-4680-908d-06002062928b
# ╟─f670bb05-ce91-4b7f-9012-816147ec6c12
# ╟─232ae84f-d1dd-40c1-8369-4476a35e2b6a
