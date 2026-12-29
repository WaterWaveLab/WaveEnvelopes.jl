# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
@testset "The fourth mean before and after projection" begin
    # Convolve in exact integers. The tangent is represented by twice its value.
    a(j) = j == -1 ? 2im : j in (0,1) ? 1+0im : 0im
    function contribution(j)
        c = sum(a(l)*conj(a(m))*a(j-l+m) for l in -1:1, m in -1:1)
        v = sum(a(l)*conj(a(m))*(j-l+m)*im*a(j-l+m) for l in -1:1, m in -1:1)
        gradient = j^3*a(j)+6im*v
        return real(conj(gradient)*im*(2c-j^2*a(j)))
    end
    @test contribution.([-3,-2,2,3]) == [0,96,-24,0]
    @test sum(contribution,-1:1) == -72
    @test sum(contribution,-3:3) == 0
end

@testset "Near neighbours and a quartet sharing action" begin
    p = MajdaMcLaughlinTabak(points=31)
    setprecision(256) do
        for (q,h,a) in ((1e4,1e-3,1e-2),(1e6,1e-2,1e-2),(1e4,1e-4,1e-3),(4.,1.,0.4))
            k, δ, A = BigFloat.((q,h,a))
            x, y = sqrt(k+δ), sqrt(k-δ)
            D = (x+y)/2-sqrt(k)+A^2*((1/x+1/y)/sqrt(k)-1/k)
            B² = A^4/(k*x*y)
            g = sqrt(B²-D^2)
            for K in (-h,h), Q in (-q,q)
                @test abs(sideband_growth(p,Q,K,a)-g) <= eps(Float64(g))
            end
        end
    end
    a = coefficients(p,x -> cis(3x)+cis(4x+1)/2+cis(5x)/3)
    r = transfer(p,a)
    rate = sin(2)/(12sqrt(sqrt(15)))
    @test r[4:6] ≈ rate .* [1,-2,1] atol=64eps()
    @test abs(sum(r)) <= 64eps()
    @test frequency(p,4,1/2) == 33/16
end

@testset "Combine rates before summing" begin
    p = CubicSchroedinger(points=3,growth=[2.0^60,1,0],damping=[2.0^60,0,0])
    input = budget(p,ComplexF64[1,1,0])
    @test input.action == 2
    @test input.growth.action == input.damping.action
end
