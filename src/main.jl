################################################################################
################################################################################
################################ Main function #################################
################################################################################
################################################################################

include("edge.jl"); include("prob.jl")


using Polymake
const pm = Polymake


mutable struct TwoDimDist

    """
    Mutable struct for representing a probabilistic polytope.

    # Fields
    - `ProbInequalities`: Matrix of inequalities.
    - `ProbEquations`: Matrix of equations.
    - `ProbPolytope`: Big object allocated for the polytope.
    - `EdgeInequalities`: A matrix of inequalities where each row corresponds to an inequality
        representing a linear combination of projectors over edges and their coefficients.
    - `EdgePolytope`: Polytope for the above inequalities

    # Constructor
    - `TwoDimDist(X::Vector{Vector}, d::Int64, T::Vector{Vector{Int}} = [])`: Constructs a `TwoDimDist` object based on the given data.
        - `X`: Array of vectors representing the simplicial set.
        - `d`: Alphabet size.
        - `T`: Optional array of twisted triangles. Defaults to an empty array.

    """

    ProbInequalities::Matrix{Int64}
    ProbEquations::Matrix{Int64}
    ProbPolytope::Polymake.LibPolymake.BigObjectAllocated

    EdgeInequalities::Matrix{Int64}
    EdgePolytope::Polymake.LibPolymake.BigObjectAllocated

    function TwoDimDist(X::Vector{Vector}, d::Int64, T = [[]])
        if d == 2
            UnderlyingProb = Prob(X,d,T)
            ProbInequalities = UnderlyingProb.ProbInequalities
            ProbEquations = UnderlyingProb.ProbEquations
            ProbPolytope = UnderlyingProb.ProbPolytope
    
            UnderlyingEdge = Edge(X,T)
            EdgeInequalities = UnderlyingEdge.EdgeInequalities
            EdgePolytope = UnderlyingEdge.EdgePolytope
    
            new(ProbInequalities, ProbEquations,ProbPolytope,EdgeInequalities,EdgePolytope)
        elseif d > 2
            UnderlyingProb = Prob(X,d,T)
            ProbInequalities = UnderlyingProb.ProbInequalities
            ProbEquations = UnderlyingProb.ProbEquations
            ProbPolytope = UnderlyingProb.ProbPolytope
    
            new(ProbInequalities,ProbEquations,ProbPolytope)
        end
    end
    
end