function _count_modeled_existing_line_thermal_limit_constraints(model; allow_missing = false)
    container = model.internal.container
    upper_key = InfrastructureSystems.Optimization.ConstraintKey{FlowRateConstraint, PSY.Line}("ub")
    lower_key = InfrastructureSystems.Optimization.ConstraintKey{FlowRateConstraint, PSY.Line}("lb")

    if allow_missing && !(haskey(container.constraints, upper_key) && haskey(container.constraints, lower_key))
        @warn "Existing-line thermal limit constraint count is unavailable"
        return nothing
    end
    haskey(container.constraints, upper_key) ||
        error("Missing upper existing-line thermal limit constraints in the model container.")
    haskey(container.constraints, lower_key) ||
        error("Missing lower existing-line thermal limit constraints in the model container.")

    return length(container.constraints[upper_key]) + length(container.constraints[lower_key])
end

"""
    print_results_summary(model, sys, load_scale, voltage_limit, quadratic_losses_voltage_limit, M,
        num_candidate_lines, num_candidate_gens, candidate_voltage_limit, violation_only,
        objective, inv_lines_fc, build_time, solve_time;
        losses_fc = nothing, validation = nothing, print_all_inv_lines = false,
        allow_missing_line_constraints = false)

Print a run summary: inputs, results (built lines first), timings, and optional
losses / PWL validation (skipped when `nothing`, e.g. lossless model or no validation).
The full `inv_lines_fc` table is printed only when `print_all_inv_lines = true`.
"""
function print_results_summary(
    model,
    sys::PSY.System,
    load_scale,
    voltage_limit,
    quadratic_losses_voltage_limit,
    M,
    num_candidate_lines::Int,
    num_candidate_gens::Int,
    candidate_voltage_limit,
    violation_only::Bool,
    objective,
    inv_lines_fc,
    build_time,
    solve_time;
    losses_fc = nothing,
    validation = nothing,
    print_all_inv_lines::Bool = false,
    allow_missing_line_constraints::Bool = false,
)
    println("\n================ INPUTS ================")
    println("System buses / lines:                   ",
        length(PSY.get_components(PSY.ACBus, sys)), " / ",
        length(PSY.get_components(PSY.Line, sys)))
    println("Load scale factor:                      ", load_scale)
    println("voltage_limit:                          ", voltage_limit)
    println("quadratic_losses_voltage_limit:         ", quadratic_losses_voltage_limit)
    println("M:                                      ", M)
    println("Number of candidate lines:              ", num_candidate_lines)
    println("Number of candidate generators:         ", num_candidate_gens)
    println("Candidate search voltage limit:         ", candidate_voltage_limit)
    println("violation_only:                         ", violation_only)
    println(
        "Number of modeled existing line thermal limit constraints: ",
        something(
            _count_modeled_existing_line_thermal_limit_constraints(
                model; allow_missing = allow_missing_line_constraints,
            ),
            "unavailable",
        ),
    )
    if !violation_only
        println(
            "Rating adjustment on no violation candidate lines: Basecase Power Flow - 5 MW",
        )
    end

    println("\n================ RESULTS ================")
    built = filter(:value => v -> v > 0.5, inv_lines_fc)
    printstyled("Built lines (inv_lines_fc = 1): ", length(unique(built.name)), "\n";
        color = :green, bold = true)
    for name in unique(built.name)
        printstyled("    ", name, "\n"; color = :green, bold = true)
    end
    println("Objective: ", objective)
    if print_all_inv_lines
        show(stdout, MIME("text/plain"), inv_lines_fc; allrows = true, allcols = true)
        println()
    end
    isnothing(losses_fc) || println("Flow-cancelling losses:\n", losses_fc)

    println("\n================ SOLUTION TIME ================")
    println("Build time: ", round(build_time; digits = 2), " s")
    println("Solve time: ", round(solve_time; digits = 2), " s")

    println("\n================ SOLVER ================")
    jump_model = model.internal.container.JuMPmodel
    for attr in ("MIPGap", "TimeLimit")
        val = try
            JuMP.get_attribute(jump_model, attr)
        catch
            "unavailable"
        end
        println("Setting ", rpad(attr * ":", 14), val)
    end
    actual_gap = try
        JuMP.relative_gap(jump_model)
    catch
        "unavailable"
    end
    println("Actual MIPGap:                          ", actual_gap)

    if !isnothing(validation)
        println("\n================ VALIDATION ================")
        println("Total modeled (PWL) loss:   ", validation.total_modeled_loss)
        println("Total true quadratic loss:  ", validation.total_true_loss)
        println("Max abs loss gap:           ", validation.max_abs_gap)
        println("Max relative loss gap:      ", validation.max_rel_gap)
    end
    return nothing
end
