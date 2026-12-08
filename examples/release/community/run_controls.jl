include(joinpath(@__DIR__,"CommunityExamples.jl"))

if abspath(PROGRAM_FILE)==@__FILE__
    exit(CommunityExamples.run_controls(ARGS))
end
