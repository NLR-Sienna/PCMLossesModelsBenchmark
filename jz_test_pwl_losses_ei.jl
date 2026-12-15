using Pkg
Pkg.activate(@__DIR__)

using CSV
using DataFrames
using JuMP
using PowerSystems
using PowerSimulations

include(joinpath(@__DIR__, "Systems", "EI", "build_ei.jl"))
include(joinpath(@__DIR__, "SiennaScripts", "FlowCancelling", "results_summary.jl"))

const EI_SYSTEM_PATH = joinpath(@__DIR__, "EI_PCM_2023_2012_agg.json")
const EI_COST_PATH = joinpath(@__DIR__, "Systems", "EI", "EI_line_costs_and_lengths.csv")

function run_ei_flow_cancelling_benchmark(
    system::PSY.System,
    cost_data::DataFrame;
    optimizer,
    results_dir::AbstractString,
    candidate_line_num::Int = 1,
    candidate_gen_num::Int = 1,
    candidate_line_limit::Float64 = 500.0,
    voltage_limit::Float64 = 500.0,
    quadratic_losses_voltage_limit::Float64 = 500.0,
    reduce_radial_branches::Bool = true,
    branch_slacks::Bool = true,
    num_pwl_segments::Int = 10,
    num_time_periods::Int = 2,
)
    num_time_periods > 0 || throw(ArgumentError("num_time_periods must be positive"))
    required_columns = (:line_name, :line_cost_millions, :amoritized_cost_per_hour)
    all(column -> column in propertynames(cost_data), required_columns) ||
        error("EI cost data must contain: $(join(required_columns, ", "))")
    allunique(cost_data.line_name) || error("EI cost data contains duplicate line names")

    println("=== EI flow-cancelling benchmark ===")
    println("Candidate lines / generators: $candidate_line_num / $candidate_gen_num")
    println("Radial reduction: $reduce_radial_branches")
    println("Selecting candidates; non-violated selected lines may be derated.")
    upgraded_arcs, _, gens_to_duplicate = find_ei_candidate_lines_and_gens(
        system, candidate_line_num, candidate_gen_num;
        optimizer,
        voltage_threshold = candidate_line_limit,
        reduce_radial_branches,
        violation_only = false,
    )

    for arc in upgraded_arcs
        lines = collect(PSY.get_components(
            line -> PSY.get_name(PSY.get_arc(line)) == PSY.get_name(arc),
            PSY.Line,
            system,
        ))
        isempty(lines) && error("No Line found for selected arc $(PSY.get_name(arc))")
        name = PSY.get_name(first(lines))
        index = findfirst(==(name), cost_data.line_name)
        isnothing(index) && error("No EI cost data for line $name")
        for column in (:line_cost_millions, :amoritized_cost_per_hour)
            value = cost_data[index, column]
            value isa Real && isfinite(value) && value > 0 ||
                error("Invalid $column for line $name: $value")
        end
    end
    add_candidate_lines_without_parallel!(system, upgraded_arcs, cost_data, num_time_periods)
    candidates = PSY.get_components(
        line -> get(PSY.get_ext(line), "is_candidate", false), PSY.Line, system,
    )
    println("Candidate lines:")
    for line in candidates
        arc = PSY.get_arc(line)
        ext = PSY.get_ext(line)
        println(
            "  ", PSY.get_name(line),
            ": ", PSY.get_name(PSY.get_from(arc)), " -> ", PSY.get_name(PSY.get_to(arc)),
            ", rating (current system units) = ", PSY.get_rating(line),
            ", project cost = ", ext["project_cost"],
            ", amortized cost/hour = ", ext["amoritized_cost_per_hour"],
        )
    end
    isempty(gens_to_duplicate) || add_candidate_generators_to_network!(system, gens_to_duplicate)

    for loss_model in (:none, :pwl)
        label = loss_model == :none ? "lossless" : "pwl"
        println("\n=== EI flow-cancelling model: $label ===")
        build_time = @elapsed model, ptdf = build_ei_flow_canceling_model(
            system;
            optimizer,
            voltage_threshold = voltage_limit,
            reduce_radial_branches,
            branch_slacks,
            losses = loss_model,
            quadratic_losses_voltage_limit,
            num_pwl_segments,
        )
        println("Build time: ", round(build_time; digits = 2), " s")
        println("PTDF buses / branches: ", length(ptdf.axes[1]), " / ", length(ptdf.axes[2]))
        solve_time = @elapsed PSI.solve!(model)
        println("Solve time: ", round(solve_time; digits = 2), " s")

        container = model.internal.container
        jump_model = PSI.get_jump_model(container)
        termination = JuMP.termination_status(jump_model)
        println("JuMP termination status: ", termination)
        JuMP.result_count(jump_model) > 0 ||
            error("No $label solution available (termination status: $termination)")
        println("Objective: ", JuMP.objective_value(jump_model))

        results = PSI.OptimizationProblemResults(model)
        investments = PSI.read_variable(
            results, PSI.VariableKey{BranchInvestmentVariable, PSY.MonitoredLine}(""),
        )
        println("Line investment decisions:\n", investments)

        losses = nothing
        validation = nothing
        if loss_model == :pwl
            losses = JuMP.value.(
                PSI.get_variable(container, LineLossTotalApproximation(), PSY.System),
            )
            println("Solved system losses (negative = loss):\n", losses)
            validation = validate_pwl_vs_quadratic_losses(model, system, ptdf)
        end

        print_results_summary(
            model, system, "not specified (provided system)", voltage_limit,
            quadratic_losses_voltage_limit, "max($M_max, candidate rating)",
            candidate_line_num, candidate_gen_num, candidate_line_limit, false,
            JuMP.objective_value(jump_model), investments, build_time, solve_time;
            losses_fc = losses,
            validation,
            print_all_inv_lines = false,
            allow_missing_line_constraints = true,
        )

        model_results_dir = joinpath(results_dir, label)
        mkpath(model_results_dir)
        variables = PSI.read_variables(results, PSI.list_variable_keys(results))
        for (name, values) in variables
            CSV.write(joinpath(model_results_dir, "$(name).csv"), values)
        end
        for (name, values) in variables
            occursin(r"Slack.*__(Line|MonitoredLine)(?:_|$)", string(name)) || continue
            nonzero_slacks = filter(
                :value => value -> !ismissing(value) && abs(value) > 1e-6,
                values,
            )
            isempty(nonzero_slacks) && continue
            println("\nNon-zero $name values:\n", nonzero_slacks)
        end
        println("Results written to: $model_results_dir")
    end
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    using Xpress
    optimizer = JuMP.optimizer_with_attributes(
        Xpress.Optimizer,
        "MIPRELSTOP" => 5e-3,
        "MAXTIME" => 244800,
    )
    system = build_ei_system(EI_SYSTEM_PATH)
    cost_data = CSV.read(EI_COST_PATH, DataFrame)
    run_ei_flow_cancelling_benchmark(
        system,
        cost_data;
        optimizer,
        results_dir = joinpath(@__DIR__, "EI_results", "500kV_Candidate_300"),
        candidate_line_num = 300,
        candidate_gen_num = 10,
        candidate_line_limit = 345.0,
        voltage_limit = 345.0,
        quadratic_losses_voltage_limit = 345.0,
    )
end
