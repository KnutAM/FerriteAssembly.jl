# # Volume integration
using Ferrite, FerriteAssembly, Printf

# In this how-to, we calculate the integral 
# of some functions of the solution.
# To start, we define the grid, dofs, and cellvalues.
grid = generate_grid(Quadrilateral, (20,20))
ip = Lagrange{RefQuadrilateral,1}()
dh = DofHandler(grid)
add!(dh, :u, ip)
add!(dh, :v, ip^2)
close!(dh)

qr = QuadratureRule{RefQuadrilateral}(2)
cv_scalar = CellValues(qr, ip)
cv_vector = CellValues(qr, ip^2);

# Since this is a how-to, we won't solve a problem 
# to get the solution, but normally, we would already 
# have defined the domain buffer (in this case we 
# just set material=nothing)
domain = setup_domainbuffer(DomainSpec(dh, nothing, (u=cv_scalar, v=cv_vector)));

# And here we just use `apply_analytical!` to get some 
# non-zero field values. 
a = zeros(ndofs(dh))
apply_analytical!(a, dh, :u, x->x⋅x)
apply_analytical!(a, dh, :v, x->Vec(x⋅x, x[2]));

# This example can be solved with the `SimpleIntegrator`,
# which is described first. However, for more advanced cases, 
# full-featured `Integrator` may be useful, and is shown after. 

# ## Using `SimpleIntegrator`
# The `SimpleIntegrator` requires a function, `f(a, ∇a, state)`, 
# and the zero values for the summation.   
sint = SimpleIntegrator((a, ∇a, state) -> (1.0, a.u, a.v), (0.0, 0.0, Vec((0.0,0.0))))
work!(sint, domain; a=a)
@printf("Volume V=∫dV = %0.5f\n", sint.val[1])
@printf("(1/V)∫ u dV = %0.5f \n", sint.val[2]/sint.val[1])
@printf("(1/V)∫ v dV  = (%0.5f, %0.5f) \n", (sint.val[3]/sint.val[1])...)

# ## Using `Integrator`
# `Integrator` requires method overloading and is suitable when 
# the high-level API of `SimpleIntegrator` is insufficient, or 
# for building special postprocessing methods for a class of 
# materials.  
# To setup this method of integration, we then create a custom 
# type to hold our values, which we must be able to mutate.
mutable struct AvgValues{T}
    volume::T   # V=∫ dV
    u::T        # ∫ u dV 
    v::Vec{2,T} # ∫ v dV
end
AvgValues() = AvgValues(0.0, 0.0, zero(Vec{2}));

# We then overload the `integrate_cell`
# function to get the desired volume-averaged values,
# noting that here we have access to, e.g., `cellvalues`,
# and `cellbuffer`, in contrast to when using `SimpleIntegrator`.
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

# Once everything is set up, the usage is the same. 
vals = AvgValues()
work!(Integrator(vals), domain; a=a);

@printf("Volume V=∫dV = %0.5f\n", vals.volume)
@printf("(1/V)∫ u dV = %0.5f \n", vals.u/vals.volume)
@printf("(1/V)∫ v dV  = (%0.5f, %0.5f) \n", (vals.v/vals.volume)...)

# ## Multithreading of the `Integrator`
# The default is that an `Integrator` is always running sequentially, even if
# `threading = true` is passed to `setup_domainbuffer(s)`. But by overloading
# some functions (see the [`Integrator`](@ref) docstring), we can run in threaded.
# ### Multithreading implementation
# First, we need to tell how a local (per task) object should be created:
FerriteAssembly.create_local(base::AvgValues) = AvgValues(zero(base.volume), zero(base.u), zero(base.v))

# Next, we tell what information should be transferred from the base object to the local (per task)
# object before integrating. In this case (and usually), nothing needs to be done here so make this a no-op.
FerriteAssembly.scatter!(::AvgValues, ::AvgValues) = nothing # No need to do anything 

# The final functionality we need, is how to add the results from a local (per task) object
# to the base object, and then reset the values in the local object to their initial values.
function FerriteAssembly.gather!(base::AvgValues, task::AvgValues)
    ## Add the values
    base.volume += task.volume
    base.u += task.u
    base.v += task.v
    ## Reset `task`'s values to zero
    task.volume = zero(task.volume)
    task.u = zero(task.u)
    task.v = zero(task.v)
end

# And finally, we must tell FerriteAssembly that we have implemented the required features and want
# integration of `AvgValues` to run threaded if we give a threaded domain buffer:
FerriteAssembly.can_thread(::Integrator, ::AvgValues) = true

# ### Multithreading setup and run
# Now we can simply specify that our domain buffer should be threaded
domain_threaded = setup_domainbuffer(DomainSpec(dh, nothing, (u=cv_scalar, v=cv_vector)); threading = true);

# Create a new AvgValues (to allow comparison with the previous)
vals_threaded = AvgValues()

# And perform the integration
work!(Integrator(vals_threaded), domain_threaded; a=a);

# And test that we get the same results
using Test
Test.print_test_results( #hide
@testset "threaded" begin
    @test vals_threaded.volume ≈ vals.volume
    @test vals_threaded.u ≈ vals.u
    @test vals_threaded.v ≈ vals.v
end
) #hide

# And as a small trick to check that it actually ran threaded, we re-implement the scatter to 
# add 1 to the volume for each local, such that we should get volume + number of tasks
function FerriteAssembly.scatter!(task::AvgValues, ::AvgValues)
    task.volume = 1
end
vals_dummy = AvgValues()
work!(Integrator(vals_dummy), domain_threaded; a=a);
@show vals_dummy.volume - vals.volume

# Which matches the number of tasks (internal function)
@test FerriteAssembly.get_num_tasks(domain_threaded) ≈ (vals_dummy.volume - vals.volume)

# Before ending, we reset to not keep this stupid definition around :) 
FerriteAssembly.scatter!(::AvgValues, ::AvgValues) = nothing