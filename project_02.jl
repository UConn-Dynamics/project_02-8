### A Pluto.jl notebook ###
# v0.20.21

using Markdown
using InteractiveUtils

# ╔═╡ f17103ea-06bf-11f1-a2b0-79e68ed152eb
md"""# Project_02 - Multibody kinematic modeling

![Dual slider kinematics project](https://raw.githubusercontent.com/cooperrc/me5180-project_02/refs/heads/main/dual-slider.svg)

In this project, a rigid bar is connected to two sliding pistons along
the diagonal tracks. As the pistons move along the tracks, the rigid bar rotates at a constant rate, $\dot{\theta}_3 = 2~rad/s$. The figure above has three _relative_ ccoordinate systems that move with the bodies:

1. $x_1-y_1-$ describes piston 1 position and orientation, $\theta_1$
2. $x_2-y_2-$ describes piston 2 position and orientation, $\theta_2$
3. $x_3-y_3-$ describes the rigid bar position and orientation, $\theta_3$

Each of the pistons are on tracks at $\pm 45^o$ and the rotating rigid
bar is 10 cm. The hinges are mounted to the center of the pistons
connecting the ends of the rigid bar. 
 
In this project, you need to 

1. determine constraint equations $C(\mathbf{q},~t)$
2. solve for the velocities, $\dot{q}$ and accelerations, $\ddot{q}$
3. visualize the motion of the system as the rigid bar goes through at least one full rotation
"""

# ╔═╡ 0d9be664-d7c5-4084-add2-25e5418742d6


# ╔═╡ 00000000-0000-0000-0000-000000000001
PLUTO_PROJECT_TOML_CONTENTS = """
[deps]
"""

# ╔═╡ 00000000-0000-0000-0000-000000000002
PLUTO_MANIFEST_TOML_CONTENTS = """
# This file is machine-generated - editing it directly is not advised

julia_version = "1.12.4"
manifest_format = "2.0"
project_hash = "71853c6197a6a7f222db0f1978c7cb232b87c5ee"

[deps]
"""

# ╔═╡ Cell order:
# ╟─f17103ea-06bf-11f1-a2b0-79e68ed152eb
# ╠═0d9be664-d7c5-4084-add2-25e5418742d6
# ╟─00000000-0000-0000-0000-000000000001
# ╟─00000000-0000-0000-0000-000000000002

# ╔═╡ 0d9be664-d7c5-4084-add2-25e5418742d6
using Symbolics, NonlinearSolve, Plots, LinearAlgebra

# ╔═╡ c05524ce-441e-4935-b248-45061473cbe1
md"""
## 1. Geometry and symbolic variables
"""

# ╔═╡ a1b2c3d4-1234-5678-9abc-def012345678
begin
    # Constants
    L = 0.1
    ω = 2.0
    α = π/4      # track angle of piston 1
    β = -π/4     # track angle of piston 2

    @variables t s1 s2 θ3
    q = [s1, s2]
end

# ╔═╡ b2c3d4e5-2345-6789-bcde-f123456789ab
md"""

## 2. Constraint equations
"""

# ╔═╡ c3d4e5f6-3456-7890-cdef-123456789abc
begin
    r1 = [s1*cos(α), s1*sin(α)]
    r2 = [s2*cos(β), s2*sin(β)]
    bar_vec = r2 - r1
    C_expr = [
        bar_vec[1] - L*cos(θ3),
        bar_vec[2] - L*sin(θ3)
    ]
end

# ╔═╡ d4e5f6g7-4567-8901-def0-123456789abc
md"""

"""

# ╔═╡ e5f6g7h8-5678-9012-ef01-23456789abcd
C_func(q, t_val) = [
    q[2]*cos(β) - q[1]*cos(α) - L*cos(ω*t_val),
    q[2]*sin(β) - q[1]*sin(α) - L*sin(ω*t_val)
]

# ╔═╡ f6g7h8i9-6789-0123-f012-3456789abcde
md"""

## 3. Solving for positions $\mathbf{q}(t)$
"""

# ╔═╡ g7h8i9j0-7890-1234-0123-456789abcdef
begin
    # Time span: one full rotation (period T = 2π/ω)
    T_full = 2π/ω
    N = 100
    t_vals = range(0, T_full, length=N)

    # Storage for positions and velocities
    q_vals = zeros(N, 2)
    dq_vals = zeros(N, 2)

    # Initial guess (at t=0, s1 = s2 = 0 works)
    q_guess = [0.0, 0.0]

    for (i, t0) in enumerate(t_vals)
        # Define the residual function for NonlinearSolve
        function resid!(res, q, p)
            res[1] = q[2]*cos(β) - q[1]*cos(α) - L*cos(ω*t0)
            res[2] = q[2]*sin(β) - q[1]*sin(α) - L*sin(ω*t0)
        end
        prob = NonlinearProblem(resid!, q_guess)
        sol = solve(prob, NewtonRaphson())
        q_vals[i, :] = sol.u
        q_guess = sol.u   # warm start for next time step
    end
end

# ╔═╡ h8i9j0k1-8901-2345-1234-56789abcdef0
md"""
## 4. Solving for velocities $\dot{\mathbf{q}}(t)$

"""
# ╔═╡ i9j0k1l2-9012-3456-2345-6789abcdef01
begin
    # Symbolic Jacobian of C with respect to q = [s1, s2]
    J_sym = Symbolics.jacobian(C_expr, q)
    # Partial derivative with respect to time (t appears only in θ3 = ω t)
    Ct_sym = Symbolics.derivative.(C_expr, t)
end

# ╔═╡ j0k1l2m3-0123-4567-3456-7890abcdef01
md"""

"""

# ╔═╡ k1l2m3n4-1234-5678-4567-8901abcdef01
begin
    for i in 1:N
        t0 = t_vals[i]
        s1_val = q_vals[i,1]
        s2_val = q_vals[i,2]
        θ3_val = ω * t0

        # Substitute numeric values into Jacobian and Ct
        J_num = substitute.(J_sym, Dict(s1 => s1_val, s2 => s2_val, θ3 => θ3_val))
        Ct_num = substitute.(Ct_sym, Dict(s1 => s1_val, s2 => s2_val, θ3 => θ3_val, t => t0))

        # Convert to floating‑point matrices/vectors
        J_mat = Float64.(J_num)
        Ct_vec = Float64.(Ct_num)

        # Solve J * dq = -Ct
        dq = J_mat \ (-Ct_vec)
        dq_vals[i, :] = dq
    end
end

# ╔═╡ l2m3n4o5-2345-6789-5678-9012abcdef01
md"""
## 5. Plot positions and velocities
"""

# ╔═╡ m3n4o5p6-3456-7890-6789-0123abcdef01
begin
    plot(t_vals, q_vals[:,1], label="s₁(t)", xlabel="Time [s]", ylabel="Position [m]")
    plot!(t_vals, q_vals[:,2], label="s₂(t)")
    title!("Piston displacements along tracks")
end

# ╔═╡ n4o5p6q7-4567-8901-7890-1234abcdef01
begin
    plot(t_vals, dq_vals[:,1], label="ds₁/dt", xlabel="Time [s]", ylabel="Velocity [m/s]")
    plot!(t_vals, dq_vals[:,2], label="ds₂/dt")
    title!("Piston velocities")
end

# ╔═╡ o5p6q7r8-5678-9012-8901-2345abcdef01
md"""
## 6. Animation of the mechanism

"""

# ╔═╡ p6q7r8s9-6789-0123-9012-3456abcdef01
begin
    function animate_dual_slider()
        anim = @animate for i in 1:N
            t0 = t_vals[i]
            s1 = q_vals[i,1]
            s2 = q_vals[i,2]

            # Piston positions in Cartesian coordinates
            p1 = [s1*cos(α), s1*sin(α)]
            p2 = [s2*cos(β), s2*sin(β)]

            # Draw tracks (from origin outwards)
            track_len = 0.15
            tr1_x = [0, track_len*cos(α)]
            tr1_y = [0, track_len*sin(α)]
            tr2_x = [0, track_len*cos(β)]
            tr2_y = [0, track_len*sin(β)]

            plot(tr1_x, tr1_y, linewidth=2, color=:gray, label="Track 1")
            plot!(tr2_x, tr2_y, linewidth=2, color=:gray, label="Track 2")
            # Pistons
            scatter!([p1[1]], [p1[2]], markersize=8, color=:blue, label="Piston 1")
            scatter!([p2[1]], [p2[2]], markersize=8, color=:red, label="Piston 2")
            # Connecting bar
            plot!([p1[1], p2[1]], [p1[2], p2[2]], linewidth=4, color=:black, label="Bar")

            xlims!(-0.12, 0.12)
            ylims!(-0.12, 0.12)
            title!("Dual slider mechanism, t = $(round(t0, digits=3)) s")
            xlabel!("x [m]")
            ylabel!("y [m]")
            legend=:bottomright
        end
        gif(anim, "dual_slider_animation.gif", fps=25)
    end
    animate_dual_slider()
end

# ╔═╡ 00000000-0000-0000-0000-000000000001
md"""
