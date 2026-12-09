"""
    Integrator(val::V; domains=nothing)

Integrate over the domain by modifying the value `val` for each cell in the function 
`integrate_cell`, which should be overloaded for the specific combination of `val::V` 
and the material for that cell. `V` must be a mutable type.

Specify `domains` to only integrate over a part of the grid.
It should contain the names of the domains to integrate over.
Single, `String`, or collections; `Set{String}`, `AbstractVector{String}`, or `NTuple{N,String}`
inputs are supported. If `domains=nothing`, all domains are integrated. 

Running the integrator threaded requires implementing the following methods:
* `FerriteAssembly.can_thread(::Integrator, val::V) = true` (defaults to false for `V=Any`)
* `FerriteAssembly.create_local(val::V)`: Return a copy of `val` that can be accumulated separately
* `FerriteAssembly.gather!(base::V, task::V)`: Add the contribution from `task` to `base`, and reset 
   (typically to zero) `task`.
* `FerriteAssembly.scatter!(task::V, base::V)`: Add any information from the `base` to `task` before
  starting to add values to `task`: Normally, this is a no-op and can be implemented as
  `FerriteAssembly.scatter!(::V, ::V) = nothing`
"""
struct Integrator{T,D<:Union{Nothing,Set{String}}}
    val::T
    domains::D # Which domains to integrate over
end
Integrator(val; domains=nothing) = Integrator(val, domains)
Integrator(val, domains::Union{AbstractVector{String},NTuple{<:Any,String}}) = Integrator(val, Set(domains))
Integrator(val, domain::String) = Integrator(val, Set((domain,)))
# Properties:
can_thread(ig::Integrator) = can_thread(ig, ig.val)
skip_this_domain(::Integrator{<:Any,Nothing}, ::String) = false
skip_this_domain(ig::Integrator{<:Any,<:Set}, name::String) = name ∉ ig.domains

# Threading
# Default to false, user can overload for their `T`, but then should implement
# FerriteAssembly.create_local, FerriteAssembly.gather!, and `FerriteAssembly.scatter!`,
# where the latter usually is a no-op.
can_thread(::Integrator, ::Any) = false
create_local(ig::Integrator) = Integrator(create_local(ig.val), ig.domains)
scatter!(task::Integrator, base::Integrator) = scatter!(task.val, base.val)
gather!(base::Integrator, task::Integrator) = gather!(base.val, task.val)

"""
    integrate_cell!(val, cell_state, ae, material, cv, cellbuffer)

Function to be overloaded for `val` (potentially in combination with `material`),
and will be called when using [`Integrator`](@ref). Mutate `val` to add to the result.

The order of the inputs is chosen to follow the element routines
"""
function integrate_cell! end

function work_single_cell!(assembler::Integrator, cellbuffer)
    cv = get_values(cellbuffer)
    m = get_material(cellbuffer)
    cell_state = get_state(cellbuffer)
    ae = get_ae(cellbuffer)
    integrate_cell!(assembler.val, cell_state, ae, m, cv, cellbuffer)
end

"""
    integrate_facet!(val, ae, material, fv, facetbuffer)

Function to be overloaded for `val` (potentially in combination with `material`),
and will be called when using [`Integrator`](@ref). Mutate `val` to add to the result.

The order of the inputs is chosen to follow the element routines
"""
function integrate_facet! end

function work_single_facet!(assembler::Integrator, facetbuffer)
    cv = get_values(facetbuffer)
    m = get_material(facetbuffer)
    ae = get_ae(facetbuffer)
    integrate_facet!(assembler.val, ae, m, cv, facetbuffer)
end

"""
    SimpleIntegrator(fun::Function, val; domains=nothing)

Calculate the integrals
```math
\\int_\\Omega f(u, \\nabla u, s)\\, \\mathrm{d}\\Omega
\\int_\\Gamma f(u, \\nabla u, n)\\, \\mathrm{d}\\Gamma 
```
for cell and facet domains respectively. Since a single domain dictionary cannot mix cell
and facet domains, combining both integrals requires calling `work!` with `integrator` once
per dictionary; the results accumulate in `integrator.val`.
For single-field problems, `u` is the current function value, `∇u` the current function gradient.
For multi-field problem, `u` and `∇u` are `NamedTuple`s,
where the keys in `u` and `∇u` are the fieldnames. 

For cell domains, `qp_state` the current state in the current quadrature point. 
This assumes that `cell_state::AbstractVector`, otherwise, `qp_state = cell_state`.  
For facet domains, `n` is the facet normal vector. 

It is the user's responsibility that `fun(args...)::typeof(val)`. 
Additionally, the type of `val` must support
- `val + val`
- `val * x` (where `x::Real`)
- `zero(val)`
One exception to these requirements; `val::Tuple`, 
if the elements of the tuple fulfills those requirements.

Specify `domains` to only integrate over a part of the grid.
It should contain a subset of the keys provided to `setup_domainbuffers`.
Single, `String`, or collections; `Set{String}`, `AbstractVector{String}`, or `NTuple{N,String}`
inputs are supported. If `domains=nothing`, all domains are integrated. 

**Example:** *Calculate the average value and gradient* \\
We assume that we have done the setup: `buffer = setup_domainbuffer(...)`,\\
assembled `K` and `r`, and solved `a=K\\r`
```julia
integrator = SimpleIntegrator((u, ∇u, state)->(1.0, u, ∇u), (0.0, 0.0, zero(Vec{dim})))
work!(integrator, buffer; a=a)
area = integrator.val[1]
u_avg = integrator.val[2]/area 
∇u_avg = integrator.val[3]/area
```
If the `buffer` is setup to be threaded, this calculation will also be threaded. 
"""
mutable struct SimpleIntegrator{F<:Function, T, D<:Union{Nothing,Set{String}}}
    const fun::F
    val::T
    domains::D
end
SimpleIntegrator(fun::Function, val; domains=nothing) = SimpleIntegrator(fun, val, domains)
function SimpleIntegrator(fun::Function, val, domains::Union{AbstractVector{String},NTuple{<:Any,String}})
    return SimpleIntegrator(fun, val, Set(domains))
end
SimpleIntegrator(fun::Function, val, domain::String) = SimpleIntegrator(fun, val, Set((domain,)))

# Properties:
can_thread(::SimpleIntegrator) = true
can_thread_shared_dofs(::SimpleIntegrator) = true # Only accumulates into task local values
skip_this_domain(::SimpleIntegrator{<:Function,<:Any,Nothing}, ::String) = false
skip_this_domain(ig::SimpleIntegrator{<:Function,<:Any,<:Set}, name::String) = name ∉ ig.domains

function work_single_cell!(assembler::SimpleIntegrator, cellbuffer)
    return work_single_cell!(Integrator(assembler), cellbuffer)
end

function work_single_facet!(assembler::SimpleIntegrator, facetbuffer)
    return work_single_facet!(Integrator(assembler), facetbuffer)
end

# Helper function to get state for qp for both vector and non-vector cell_state 
_get_qp_state(cell_state::AbstractVector, i) = cell_state[i]
_get_qp_state(cell_state, _) = cell_state # If not vector, just send the full. Up to user to know. 

# Updating of the value 
function add_to_val!(integrator::SimpleIntegrator{<:Function,<:Tuple}, f_val::Tuple, dΩ)
    integrator.val = map((v,f)-> v + f*dΩ, integrator.val, f_val)
end
function add_to_val!(integrator::SimpleIntegrator, f_val, dΩ)
    integrator.val += f_val*dΩ
end
zero_val!(integrator::SimpleIntegrator{<:Function,<:Tuple}) = (integrator.val = map(zero, integrator.val))
zero_val!(integrator::SimpleIntegrator) = (integrator.val = zero(integrator.val))

function integrate_cell!(integrator::SimpleIntegrator, cell_state, ae, ::Any, cv::AbstractCellValues, cellbuffer)
    fieldnames = _spatial_fieldnames(cellbuffer)
    length(fieldnames) == 1 || throw(DimensionMismatch("Only one field supported for `CellValues`"))
    dr = dof_range(cellbuffer, first(fieldnames))
    for q_point in 1:getnquadpoints(cv)
        dΩ = getdetJdV(cv, q_point)
        u = function_value(cv, q_point, ae, dr)
        ∇u = function_gradient(cv, q_point, ae, dr)
        f_val = integrator.fun(u, ∇u, _get_qp_state(cell_state, q_point))
        add_to_val!(integrator, f_val, dΩ)
    end
end

function integrate_cell!(integrator::SimpleIntegrator, cell_state, ae, ::Any, cv::NamedTuple, cellbuffer)
    length(_spatial_fieldnames(cellbuffer)) == length(cv) || throw(DimensionMismatch("Number of fields must match length of cellvalues tuple"))
    cv0 = first(values(cv))
    for q_point in 1:getnquadpoints(cv0)
        dΩ = getdetJdV(cv0, q_point)
        # Haven't benchmarked and `NamedTuple`s are tricky: Might need optimization to avoid dynamical dispatch/allocs:
        u = NamedTuple{keys(cv)}(map((k,v) -> function_value(v, q_point, ae, dof_range(cellbuffer, k)), keys(cv), values(cv)))
        ∇u = NamedTuple{keys(cv)}(map((k,v) -> function_gradient(v, q_point, ae, dof_range(cellbuffer, k)), keys(cv), values(cv)))
        f_val = integrator.fun(u, ∇u, _get_qp_state(cell_state, q_point))
        add_to_val!(integrator, f_val, dΩ)
    end
end

function integrate_facet!(integrator::SimpleIntegrator, ae, ::Any, fv::AbstractFacetValues, facetbuffer)
    fieldnames = _spatial_fieldnames(facetbuffer)
    length(fieldnames) == 1 || throw(DimensionMismatch("Only one field supported for single `FacetValues`"))
    dr = dof_range(facetbuffer, first(fieldnames))
    for q_point in 1:getnquadpoints(fv)
        dΩ = getdetJdV(fv, q_point)
        u = function_value(fv, q_point, ae, dr)
        ∇u = function_gradient(fv, q_point, ae, dr)
        f_val = integrator.fun(u, ∇u, getnormal(fv, q_point))
        add_to_val!(integrator, f_val, dΩ)
    end
end

function integrate_facet!(integrator::SimpleIntegrator, ae, ::Any, fv::NamedTuple, facetbuffer)
    length(_spatial_fieldnames(facetbuffer)) == length(fv) || throw(DimensionMismatch("Number of fields must match length of facetvalues tuple"))
    fv0 = first(values(fv))
    for q_point in 1:getnquadpoints(fv0)
        dΩ = getdetJdV(fv0, q_point)
        # Haven't benchmarked and `NamedTuple`s are tricky: Might need optimization to avoid dynamical dispatch/allocs:
        u = NamedTuple{keys(fv)}(map((k,v) -> function_value(v, q_point, ae, dof_range(facetbuffer, k)), keys(fv), values(fv)))
        ∇u = NamedTuple{keys(fv)}(map((k,v) -> function_gradient(v, q_point, ae, dof_range(facetbuffer, k)), keys(fv), values(fv)))
        f_val = integrator.fun(u, ∇u, getnormal(fv0, q_point))
        add_to_val!(integrator, f_val, dΩ)
    end
end

create_local(integrator::SimpleIntegrator) = SimpleIntegrator(integrator.fun, zero(integrator.val), integrator.domains)
create_local(integrator::SimpleIntegrator{<:Function,<:Tuple}) = SimpleIntegrator(integrator.fun, map(zero, integrator.val), integrator.domains)
scatter!(::SimpleIntegrator, ::SimpleIntegrator) = nothing
function gather!(base::TI, task::TI) where {TI<:SimpleIntegrator}
    add_to_val!(base, task.val, 1)
    zero_val!(task)
    return nothing
end
