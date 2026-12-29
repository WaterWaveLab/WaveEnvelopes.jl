# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

using Aqua, Documenter, ExplicitImports

@test isnothing(check_no_implicit_imports(WaveEnvelopes))
@test isnothing(check_no_stale_explicit_imports(WaveEnvelopes))
@test isnothing(check_all_explicit_imports_are_public(WaveEnvelopes))

@test passed(check_help(WaveEnvelopes))
@test mktempdir() do root
    mkdir(joinpath(root, "src"))
    format = Documenter.HTML(edit_link = nothing, disable_git = true)
    Documenter.makedocs(; root, format, sitename = "WaveEnvelopes", remotes = nothing,
                        doctest = :only, modules = [WaveEnvelopes])
    true
end
for file in ("README.md","AGENTS.md","llms.txt")
    examples = collect(eachmatch(r"```julia\n(.*?)```"s, read(joinpath(@__DIR__,"..",file),String)))
    @test !isempty(examples)
    for block in examples
        @test (include_string(Module(),block[1],file); true)
    end
end
root = pkgdir(WaveEnvelopes)
readme = read(joinpath(root, "README.md"), String)
@test length(split(readme)) <= 800
for block in eachmatch(r"```(?:sh|julia)\n(.*?)```"s, readme)
    @test all(line -> textwidth(line) <= 80, eachline(IOBuffer(block[1])))
end
for (name, page) in (("carrier", "growth"), ("input", "balance"), ("cuts", "spectrum"),
                     ("focusing", "focus"), ("filter", "choice"),
                     ("compare", "choice"), ("shoal", "bottom"), ("swell", "groups"))
    text = read(joinpath(root, "docs", "src", "$page.md"), String)
    @test occursin("[$name](@example)", text)
    path = joinpath(root, "docs", "examples", "$name.jl")
    @test all(line -> textwidth(line) <= 80, eachline(path))
    lesson = Module()
    @test (include_string(lesson, read(path, String), path); true)
    # The fresh module and its methods were just defined by include_string.
    Base.invokelatest() do
        if name == "focusing"
            @test abs(lesson.pulse(0.0, 0.0)) ≈ 1 + sqrt(2)
            @test lesson.focus_error(31, 1e-10) > 1e-6
            @test lesson.focus_error(63, 1e-6) < 1e-6
            @test lesson.focus_error(63, 1e-10) < 1e-10
        elseif name == "filter"
            start = coefficients(lesson.cut, lesson.wide, lesson.seed)
            err = norm(surface_elevation(lesson.cut, start) - lesson.η)/norm(lesson.η)
            @test 0.079 < err < 0.080
            full = surface_elevation(lesson.wide, lesson.a)
            @test 0.079 < norm(lesson.early - full)/norm(full) < 0.080
            @test 0.0049 < norm(lesson.early - lesson.late)/norm(lesson.late) < 0.0052
        end
    end
end
Aqua.test_all(WaveEnvelopes)
