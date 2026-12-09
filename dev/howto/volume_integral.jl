using Ferrite, FerriteAssembly, Printf

grid = generate_grid(Quadrilateral, (20,20))
ip = Lagrange{RefQuadrilateral,1}()
dh = DofHandler(grid)
add!(dh, :u, ip)
add!(dh, :v, ip^2)
close!(dh)

qr = QuadratureRule{RefQuadrilateral}(2)
cv_scalar = CellValues(qr, ip)
cv_vector = CellValues(qr, ip^2);

domain = setup_domainbuffer(DomainSpec(dh, nothing, (u=cv_scalar, v=cv_vector)));

a = zeros(ndofs(dh))
apply_analytical!(a, dh, :u, x->x⋅x)
apply_analytical!(a, dh, :v, x->Vec(x⋅x, x[2]));

sint = SimpleIntegrator((a, ∇a, state) -> (1.0, a.u, a.v), (0.0, 0.0, Vec((0.0,0.0))))
work!(sint, domain; a=a)
@printf("Volume V=∫dV = %0.5f\n", sint.val[1])
@printf("(1/V)∫ u dV = %0.5f \n", sint.val[2]/sint.val[1])
@printf("(1/V)∫ v dV  = (%0.5f, %0.5f) \n", (sint.val[3]/sint.val[1])...)

mutable struct AvgValues{T}
    volume::T   # V=∫ dV
    u::T        # ∫ u dV
    v::Vec{2,T} # ∫ v dV
end
AvgValues() = AvgValues(0.0, 0.0, zero(Vec{2}));

function FerriteAssembly.integrate_cell!(vals::AvgValues, state, ae, material, cellvalues, cellbuffer)
    dru = dof_range(cellbuffer, :u)
    drv = dof_range(cellbuffer, :v)
    cvu = cellvalues.u
    cvv = cellvalues.v
    for q_point in 1:getnquadpoints(cvu)
        dV = getdetJdV(cvu, q_point)
        u = function_value(cvu, q_point, ae, dru)
        v = function_value(cvv, q_point, ae, drv)
        vals.volume += dV
        vals.u += u*dV
        vals.v += v*dV
    end
end

vals = AvgValues()
work!(Integrator(vals), domain; a=a);

@printf("Volume V=∫dV = %0.5f\n", vals.volume)
@printf("(1/V)∫ u dV = %0.5f \n", vals.u/vals.volume)
@printf("(1/V)∫ v dV  = (%0.5f, %0.5f) \n", (vals.v/vals.volume)...)

FerriteAssembly.create_local(base::AvgValues) = AvgValues(zero(base.volume), zero(base.u), zero(base.v))

FerriteAssembly.scatter!(::AvgValues, ::AvgValues) = nothing # No need to do anything

function FerriteAssembly.gather!(base::AvgValues, task::AvgValues)
    # Add the values
    base.volume += task.volume
    base.u += task.u
    base.v += task.v
    # Reset `task`'s values to zero
    task.volume = zero(task.volume)
    task.u = zero(task.u)
    task.v = zero(task.v)
end

FerriteAssembly.can_thread(::Integrator, ::AvgValues) = true

domain_threaded = setup_domainbuffer(DomainSpec(dh, nothing, (u=cv_scalar, v=cv_vector)); threading = true);

vals_threaded = AvgValues()

work!(Integrator(vals_threaded), domain_threaded; a=a);

using Test
@testset "threaded" begin
    @test vals_threaded.volume ≈ vals.volume
    @test vals_threaded.u ≈ vals.u
    @test vals_threaded.v ≈ vals.v
end
nothing #hide

function FerriteAssembly.scatter!(task::AvgValues, ::AvgValues)
    task.volume = 1
end
vals_dummy = AvgValues()
work!(Integrator(vals_dummy), domain_threaded; a=a);
@show vals_dummy.volume - vals.volume

@test FerriteAssembly.get_num_tasks(domain_threaded) ≈ (vals_dummy.volume - vals.volume)

FerriteAssembly.scatter!(::AvgValues, ::AvgValues) = nothing

# This file was generated using Literate.jl, https://github.com/fredrikekre/Literate.jl
