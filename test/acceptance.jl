using SphereSecondMomentProof, TOML, Test

@testset "Five-sphere autonomous acceptance" begin
    output=run_ssmp(n=5,mode=:both,graphs="all",action=:run)
    minimum=TOML.parsefile(joinpath(output,"minimum-verdicts.toml"))
    summary=TOML.parsefile(joinpath(output,"summary.toml"))
    @test minimum["global_result_status"]=="five_sphere_value_and_equality_closed"
    @test minimum["equality_status"]=="unique_triangular_bipyramid_orbit"
    @test length(minimum["graph_verdicts"])==20
    @test length(minimum["case_verdicts"])==81
    @test summary["covered_cases"]==87
    @test summary["expected_cases"]==91
end
