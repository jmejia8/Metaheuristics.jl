##################################################################
# Source code taken from: https://github.com/jbytecode/MCCGA
# Credits to corresponding author.
##################################################################
include("utils.jl")

mutable struct MCCGA <: AbstractParameters
    N::Int # population size
    maxsamples::Int
    mutation::Float64
    probvector::Vector{Float64}
    use_local_search::Bool
end

"""
    MCCGA(;N, maxsamples)

### Parameters:

- `N` population size. Default is 100.
- `maxsamples` maximum number of samples. Default is 10000.

### Description 

MCCGA method implements the Machine-coded genetic algorithms for real valued optimization problems. 
The algorithm is based on the concept of a compact genetic algorithm but with a machine-coded representation 
using IEEE-754 floating point encoding standard. In the first stage of the algorithm, `maxsamples` number 
of samples are generated within the range of function domain. This process is required to obtain a vector
of probabilities for each single bit of the IEEE-754 representation. In classical CGAs, the initial vector 
of probabilities is generated using the constant probability of 0.5 whereas in MCCGA, the probability of ith bit having
a value of 1 depends on the function domain. The second step performs a CGA search but with IEEE-754 bits again. Since 
CGA does not use a population of solutions but a single vector of probabilities, the parameter `N` does not really mean 
number of solutions. Instead, it means the amount of mutation in each iteration, e.g. 1/N. 
In the last stage, a local search is performed for fine-tuning. In this implementation, Hooke & Jeeves 
direct search algorithm is used.


### References 

- Moser, Irene. "Hooke-Jeeves Revisited." 2009 IEEE Congress on Evolutionary Computation. IEEE, 2009.
- Harik, G. R., Lobo, F. G., & Goldberg, D. E. (1999). The compact genetic algorithm. IEEE transactions on evolutionary computation, 3(4), 287-297.
- Satman, M. H. & Akadal, E. (2020). Machine Coded Compact Genetic Algorithms for Real Parameter Optimization Problems . Alphanumeric Journal , 8 (1) , 43-58 . DOI: 10.17093/alphanumeric.576919
- Mehmet Hakan Satman, Emre Akadal, Makine Kodlu Hibrit Kompakt Genetik Algoritmalar Optimizasyon Yöntemi, Patent, TR, 2022/01, 2018-GE-510239

### Example

```jldoctest

julia> f, bounds, solutions = Metaheuristics.TestProblems.rastrigin();

julia> result = optimize(f, bounds, MCCGA())

+=========== RESULT ==========+
  iteration: 42833
    minimum: 0
  minimizer: [-5.677669786379456e-17, 2.7942451898022582e-39, -3.60925916059986e-33, -6.609510861086017e-34, 2.998586759675011e-32, -1.8825832500775007e-38, -3.0729484147585938e-31, 1.7675578057632446e-38, 5.127944874215823e-16, 1.9623770480857484e-19]
    f calls: 86404
 total time: 3.2839 s
+============================+
```

### Explicit Example 

```jldoctest

julia> using Metaheuristics                                                                                         
                                                              
julia> f(x::Vector{Float64})::Float64 = (x[1]-pi)^2 + (x[2]-exp(1))^2                                                                                
                                                              
julia> bounds = [ -500.0  -500.0;                                    
                   500.0  500.0]                                      

julia> result = Metaheuristics.optimize(f, bounds, MCCGA())

+=========== RESULT ==========+
  iteration: 2974
    minimum: 1.80997e-09
  minimizer: [3.1416284249228976, 2.7183048585824263]
    f calls: 6012
 total time: 1.5233 s
stop reason: Other stopping criteria.
+============================+
```
"""
function MCCGA(;
    N = 100,
    maxsamples = 10_000,
    mutation = 1 / N,
    use_local_search = true,
    kargs...,
)

    parameters = MCCGA(N, maxsamples, mutation, [], use_local_search)

    Algorithm(parameters; kargs...)
end

function initialize!(
    status,
    parameters::MCCGA,
    problem,
    information,
    options,
    args...;
    kargs...,
)

    if options.iterations == 0
        options.iterations = 100_000_000
    end

    if options.f_calls_limit == 0
        options.f_calls_limit = options.iterations * parameters.N + 1
    end

    lower = problem.search_space.lb
    upper = problem.search_space.ub

    parameters.probvector = initialprobs(
        lower,
        upper,
        options.rng,
        maxsamples = parameters.maxsamples,
    )

    # sample vectors to create an initial State
    return gen_initial_state(problem, parameters, information, options, status)
end

function update_state!(
    status,
    parameters::MCCGA,
    problem,
    information,
    options,
    args...;
    kargs...,
)

    probvector = parameters.probvector
    chsize = length(probvector)

    # parents
    ch1 = sample(probvector, options.rng)
    ch2 = sample(probvector, options.rng)

    # evaluate cost function
    sol1 = create_solution(floats(ch1), problem)
    sol2 = create_solution(floats(ch2), problem)

    sol_winner = sol1
    winner = ch1
    loser = ch2

    # check if ch2 (sol2) is better that ch1 (sol1)
    if is_better(sol2, sol1)
        sol_winner = sol2
        winner = ch2
        loser = ch1
    end

    # save in population the winner (informative only)
    # this is not used in the algorithm
    status.population[1 + status.iteration % parameters.N] = sol_winner

    # save best solution found so far
    is_better(sol_winner, status.best_sol) && (status.best_sol = sol_winner)

    for i in 1:chsize
        if winner[i] != loser[i]
            if winner[i] == 1
                probvector[i] += parameters.mutation
            else
                probvector[i] -= parameters.mutation
            end
            if probvector[i] > 1
                probvector[i] = 1
            elseif probvector[i] < 0
                probvector[i] = 0
            end
        end
    end
end

# Hooke & Jeeves only compares costs with `<`. For constrained problems the cost
# is (sum of violations, f), which orders points the same way as `is_better`.
_local_search_cost(x, fx::Real) = fx
function _local_search_cost(x, fx)
    sol = create_child(x, fx)
    return (sol.sum_violations, fval(sol))
end

function final_stage!(
        status,
        parameters::MCCGA,
        problem,
        information,
        options,
        args...;
        kargs...
    )

    status.final_time = time()
    !parameters.use_local_search && (return)
    if status.stop &&
            status.termination_status_code ∈ [EVALUATIONS_LIMIT, TIME_LIMIT, ACCURACY_LIMIT]
        return
    end

    costfunction(x) = _local_search_cost(x, evaluate(x, problem))

    probvector = parameters.probvector
    sampledvector = sample(probvector, options.rng)

    # initial solution for the local search
    initial_solution = floats(sampledvector)

    options.debug && @info "Running Hooke & Jeeve..."
    local_result = hj(costfunction, initial_solution)
    # display Hooke-Jeeves result
    options.debug && display(local_result)
    options.debug && @info "Hooke & Jeeve done!"

    # save best solution found so far!
    bestpar = local_result["par"]
    sol = create_child(bestpar, evaluate(bestpar, problem))

    status.final_time = time()
    status.f_calls = problem.f_calls

    if is_better(sol, status.best_sol)
        status.best_sol = sol
    end

    return
end

function stop_criteria!(status, parameters::MCCGA, problem, information, options)
    # check budget limitation
    if status.stop
        return
    end

    mutation = parameters.mutation
    status.stop = all(x -> (x <= mutation) || (x >= 1.0 - mutation), parameters.probvector)

    status.stop && (status.termination_status_code = OTHER_LIMIT)
end
