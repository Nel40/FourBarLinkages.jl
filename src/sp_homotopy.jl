import StaticPolynomials
const SP = StaticPolynomials
import HomotopyContinuation
const HC = HomotopyContinuation
import MultivariatePolynomials
const MP = MultivariatePolynomials

"""
    SPHomotopy(polynomials, vars) <: AbstractHomotopy

Create a homotopy using the [`StaticPolynomials`](https://github.com/JuliaAlgebra/StaticPolynomials.jl) package.
"""
struct SPHomotopy{S<:SP.PolynomialSystem} <: HC.AbstractHomotopy
    system::S
end

function SPHomotopy(polys::Vector{<:MP.AbstractPolynomial}, t::MP.AbstractVariable)
    SPHomotopy(SP.PolynomialSystem(polys; parameters=[t]))
end

Base.size(H::SPHomotopy) = (SP.npolynomials(H.system), SP.nvariables(H.system))

HC.cache(H::SPHomotopy, x, t) = HC.HomotopyNullCache()

HC.evaluate!(u, H::SPHomotopy, x, t, ::HC.HomotopyNullCache) = SP.evaluate!(u, H.system, x, t)
HC.evaluate(H::SPHomotopy, x, t, ::HC.HomotopyNullCache) = SP.evaluate(H.system, x, t)

HC.jacobian!(U, H::SPHomotopy, x, t, ::HC.HomotopyNullCache) = SP.jacobian!(U, H.system, x, t)
HC.jacobian(H::SPHomotopy, x, t, ::HC.HomotopyNullCache) = SP.jacobian(H.system, x, t)

HC.evaluate_and_jacobian!(u, U, H::SPHomotopy, x, t, ::HC.HomotopyNullCache) = SP.evaluate_and_jacobian!(u, U, H.system, x, t)
HC.evaluate_and_jacobian(H::SPHomotopy, x, t, ::HC.HomotopyNullCache) = SP.evaluate_and_jacobian(H.system, x, t)

# Updated derivative with respect to time/parameter t for modern HC compatibility
HC.dt!(u, H::SPHomotopy, x, t, ::HC.HomotopyNullCache) = begin
    J = SP.differentiate_parameters(H.system, x, t)
    u .= J[:, 1]
end

HC.dt(H::SPHomotopy, x, t, ::HC.HomotopyNullCache) = SP.differentiate_parameters(H.system, x, t)[:, 1]
