module EnergyEquationJLB

###################################
#             IMPORTS             #
###################################

#region Imports

using Plots
using LaTeXStrings
using Tables
using DataFrames
using LinearAlgebra

#endregion Imports

###################################
#            CONSTANTS            #
###################################

#region Constants

# Physical Constants
RE = 25.0 # Reynolds number
PR = 0.7 # Prandlt number
EC = 0.1 # Eckert number
Ū = 3.0 # characteristic velocity, meters per second

# Initial Conditions
INITIAL_U = Dict(
    "partA" => ((x, y) -> U0_A * y * sin(pi * x)),
    "fullyDeveloped" => ((x, y) -> 6.0 * Ū * y * (1.0 - y)),
    "realProblem" => ((x, y) -> 6.0 * Ū * y * (1.0 - y))
)
INITIAL_V = Dict(
    "partA" => ((x, y) -> V0_A * x * cos(pi * y)),
    "fullyDeveloped" => ((x, y) -> 0),
    "realProblem" => ((x, y) -> 0)
)
INITIAL_T = Dict(
    "partA" => ((x, y) -> T0_A * cos(pi * x) * sin(pi * y)),
    "fullyDeveloped" => ((x, y) -> y),
    "realProblem" => ((x, y) -> y)
)

# Boundary Conditions
BOUND_U = Dict(
    "partA" => Dict(
        "U" => ((mesh, uIn, x) -> 2.0 * # Dirichlet, no-slip
            initialU(x, mesh.yMax, mesh.uvTAndBoundsInfoSource) - uIn), 
        "D" => ((mesh, uIn, x) -> 2.0 * # Dirichlet, no-slip
            initialU(x, mesh.yMin, mesh.uvTAndBoundsInfoSource) - uIn), 
        "L" => ((mesh, uIn, y) -> 2.0 * # Dirichlet, given profile
            initialU(mesh.xMin, y, mesh.uvTAndBoundsInfoSource) - uIn), 
        "R" => ((mesh, uIn, y) -> 2.0 * # Dirichlet, given profile
            initialU(mesh.xMax, y, mesh.uvTAndBoundsInfoSource) - uIn)
    ),
    "fullyDeveloped" => Dict(
        "U" => ((mesh, uIn, x) -> 2.0 * # Dirichlet, no-slip
            initialU(x, mesh.yMax, mesh.uvTAndBoundsInfoSource) - uIn), 
        "D" => ((mesh, uIn, x) -> 2.0 * # Dirichlet, no-slip
            initialU(x, mesh.yMin, mesh.uvTAndBoundsInfoSource) - uIn), 
        "L" => ((mesh, uIn, y) -> uIn), # Neumann, shear continuity
        "R" => ((mesh, uIn, y) -> uIn) # Neumann, shear continuity
    ),
    "realProblem" => Dict(
        "U" => ((mesh, uIn, x) -> 2.0 * 
            initialU(x, mesh.yMax, mesh.uvTAndBoundsInfoSource) - uIn), 
        "D" => ((mesh, uIn, x) -> 2.0 * 
            initialU(x, mesh.yMin, mesh.uvTAndBoundsInfoSource) - uIn), 
        "L" => ((mesh, uIn, y) -> uIn), 
        "R" => ((mesh, uIn, y) -> uIn)
    )
)

BOUND_V = Dict(
    "partA" => Dict(
        "U" => ((mesh, vIn, x) -> 2.0 * 
            initialV(x, mesh.yMax, mesh.uvTAndBoundsInfoSource) - vIn), 
        "D" => ((mesh, vIn, x) -> 2.0 * 
            initialV(x, mesh.yMin, mesh.uvTAndBoundsInfoSource) - vIn), 
        "L" => ((mesh, vIn, y) -> 2.0 * 
            initialV(mesh.xMin, y, mesh.uvTAndBoundsInfoSource) - vIn), 
        "R" => ((mesh, vIn, y) -> 2.0 * 
            initialV(mesh.xMax, y, mesh.uvTAndBoundsInfoSource) - vIn)
    ),
    "fullyDeveloped" => Dict(
        "U" => ((mesh, vIn, x) -> 2.0 * 
            initialV(x, mesh.yMax, mesh.uvTAndBoundsInfoSource) - vIn), 
        "D" => ((mesh, vIn, x) -> 2.0 * 
            initialV(x, mesh.yMin, mesh.uvTAndBoundsInfoSource) - vIn), 
        "L" => ((mesh, vIn, y) -> vIn), 
        "R" => ((mesh, vIn, y) -> vIn)
    ),
    "realProblem" => Dict(
        "U" => ((mesh, vIn, x) -> 2.0 * 
            initialV(x, mesh.yMax, mesh.uvTAndBoundsInfoSource) - vIn), 
        "D" => ((mesh, vIn, x) -> 2.0 * 
            initialV(x, mesh.yMin, mesh.uvTAndBoundsInfoSource) - vIn), 
        "L" => ((mesh, vIn, y) -> vIn), 
        "R" => ((mesh, vIn, y) -> vIn)
    )
)

TOP_WALL_T = 1.0
BOTTOM_WALL_T = 0.0
RIGHT_WALL_∂T∂x = 0.0
BOUND_T = Dict(
    "partA" => Dict(
        "U" => ((mesh, TIn, x) -> TIn + mesh.Δy * ∂T∂yPartA(x, mesh.yMax)), 
        "D" => ((mesh, TIn, x) -> TIn - mesh.Δy * ∂T∂yPartA(x, mesh.yMin)), 
        "L" => ((mesh, TIn, y) -> TIn - mesh.Δx * ∂T∂xPartA(mesh.xMin, y)), 
        "R" => ((mesh, TIn, y) -> TIn + mesh.Δx * ∂T∂xPartA(mesh.xMax, y))
    ),
    "fullyDeveloped" => Dict(
        "U" => ((mesh, TIn, x) -> 2.0 * TOP_WALL_T - TIn), 
        "D" => ((mesh, TIn, x) -> 2.0 * BOTTOM_WALL_T - TIn), 
        "L" => ((mesh, TIn, y) -> 2.0 * exactFullyDevelopedT(y) - TIn), 
        "R" => ((mesh, TIn, y) -> TIn + mesh.Δx * RIGHT_WALL_∂T∂x)
    ),
    "realProblem" => Dict(
        "U" => ((mesh, TIn, x) -> 2.0 * TOP_WALL_T - TIn), 
        "D" => ((mesh, TIn, x) -> 2.0 * BOTTOM_WALL_T - TIn), 
        "L" => ((mesh, TIn, y) -> 2.0 * y - TIn), 
        "R" => ((mesh, TIn, y) -> TIn + mesh.Δx * RIGHT_WALL_∂T∂x)
    )
)

BOUNDS = Dict("T" => BOUND_T, "U" => BOUND_U, "V" => BOUND_V)

# Left, Up, and Down: Dirichlet, Right: Neumann
# Valid for both "fullyDeveloped" and "realProblem" which
# are the only scenarios utilizing time discretization
BOUND_MATRIX_ROW_T = Dict("U" => (1.0, 1.0), "D" => (1.0, 1.0), 
                          "L" => (1.0, 1.0), "R" => (1.0, -1.0))

# Geometry
DEFAULT_X_MIN = 0.0
DEFAULT_X_MAX = 5.0
DEFAULT_Y_MIN = 0.0
DEFAULT_Y_MAX = 1.0
DEFAULT_MESH_SIZE_X = 5
DEFAULT_MESH_SIZE_Y = 5

# Other Parameters
DEFAULT_INFO_SOURCE = "fullyDeveloped"
T0_A = 1
U0_A = 1
V0_A = 1

# Timing
DEFAULT_TIMESTEP = 1.00
MAXIMUM_TIMESTEPS = 100000

#endregion

###################################
#             STRUCTS             #
###################################

#region Structs

###         ###
# DEFINITIONS #
###         ###

struct Position
    i::Int16
    j::Int16
    x::Float64
    y::Float64
    isBound::Bool
    isXBound::Bool
    isYBound::Bool
    function Position(i, j, x, y, sizeX, sizeY)
        if i == 1 || i == sizeX || j == 1 || j == sizeY
            isBound = true
            if i == 1 || i == sizeX
                isXBound = true
            else
                isXBound = false
            end
            if j == 1 || j == sizeY
                isYBound = true
            else
                isYBound = false
            end
        else
            isBound = isXBound = isYBound = false
        end
        return new(i, j, x, y, isBound, isXBound, isYBound)
    end
end

mutable struct Ghost
    T::Union{Nothing,Float64}
    u::Union{Nothing,Float64}
    v::Union{Nothing,Float64}
    Ghost() = new(nothing, nothing, nothing)
end

mutable struct Node
    pos::Position
    mesh
    T::Float64
    newT::Float64
    dT::Float64
    dTld::Float64
    u::Float64
    v::Float64
    xGhost
    yGhost
    netFlux::Float64
    source::Float64
    nfxDiff::Float64
    nfyDiff::Float64
    nfxConv::Float64
    nfyConv::Float64
    function Node(pos::Position)
        if pos.isXBound
            xGhost = Ghost()
        else
            xGhost = nothing
        end
        if pos.isYBound
            yGhost = Ghost()
        else
            yGhost = nothing
        end
        return new(pos, nothing, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 
                    xGhost, yGhost, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    end
end

struct NodeCluster
    center::Node
    left::Union{Ghost, Node}
    right::Union{Ghost, Node}
    up::Union{Ghost, Node}
    down::Union{Ghost, Node}
end

struct Mesh
    xMin::Float64
    xMax::Float64
    yMin::Float64
    yMax::Float64
    sizeX::Int64
    sizeY::Int64
    Δx::Float64
    Δy::Float64
    Δt::Float64
    t::Array{Float64, 1}
    aCoeffX::Float64
    aCoeffY::Float64
    nodes::Array{Node, 2}
    uvTAndBoundsInfoSource::String

    function Mesh(xMin::Float64, xMax::Float64, 
                  yMin::Float64, yMax::Float64, 
                  sizeX::Int64, sizeY::Int64, tStep::Float64,
                  uvTAndBoundsInfoSource::String)
        nodes = Array{Node, 2}(undef, sizeY, sizeX)
        Δx = (xMax - xMin) / sizeX
        Δy = (yMax - yMin) / sizeY
        t = Array{Float64, 1}(undef, MAXIMUM_TIMESTEPS)
        t[1] = 0.0
        fill!(view(t, 2:length(t)), NaN64)
        for j=1:sizeY
            for i=1:sizeX
                x = xMin + Δx * (i - 0.5)
                y = yMin + Δy * (j - 0.5)
                newPos = Position(i, j, x, y, sizeX, sizeY)
                nodes[j, i] = Node(newPos)
            end
        end
        aCoeffX = 1.0 + 2.0 * tStep / (RE * PR * Δx ^ 2.0)
        aCoeffY = 1.0 + 2.0 * tStep / (RE * PR * Δy ^ 2.0)
        myNewMesh = new(xMin, xMax, yMin, yMax, 
                        sizeX, sizeY, Δx, Δy, tStep, t, aCoeffX, aCoeffY, 
                        nodes, uvTAndBoundsInfoSource)
        assignNodeParentMesh!(myNewMesh)
        initializeNodeTempAndVel!(myNewMesh)
        return myNewMesh
    end
end

###             ###
# CONSTRUCTORS &  #
# INITIALIZERS    #
###             ###

function assignNodeParentMesh!(mesh::Mesh)
    for node in mesh.nodes
        node.mesh = mesh
    end
end

function initializeNodeTempAndVel!(mesh::Mesh)
    for node in mesh.nodes
        node.T = initialT(node.pos.x, node.pos.y, mesh.uvTAndBoundsInfoSource)
        node.newT = node.T
        node.u = initialU(node.pos.x, node.pos.y, mesh.uvTAndBoundsInfoSource)
        node.v = initialV(node.pos.x, node.pos.y, mesh.uvTAndBoundsInfoSource)
    end
end

# Mesh using default values from constants
Mesh() = Mesh(DEFAULT_X_MIN, DEFAULT_X_MAX, DEFAULT_Y_MIN, DEFAULT_Y_MAX, 
              DEFAULT_MESH_SIZE_X, DEFAULT_MESH_SIZE_Y, 
              DEFAULT_TIMESTEP, DEFAULT_INFO_SOURCE)

# Mesh with the size and info source specified
Mesh(sizeX::Int64, sizeY::Int64, infoSource::String) = 
    Mesh(DEFAULT_X_MIN, DEFAULT_X_MAX, DEFAULT_Y_MIN, DEFAULT_Y_MAX, 
         sizeX, sizeY, DEFAULT_TIMESTEP, infoSource)

#endregion

###################################
#            FUNCTIONS            #
###################################

#region Functions

###     ###
# GIVENS  #
###     ###

#region Givens

# Computes the given x-direction flow velocity for coords (x,y)
initialU(x, y, infoSource::String) = INITIAL_U[infoSource](x, y)

# Computes the given y-direction flow velocity for coords (x,y)
initialV(x, y, infoSource::String) = INITIAL_V[infoSource](x, y)

# Computes the given initial temperature field for coords (x,y)
initialT(x, y, infoSource::String) = INITIAL_T[infoSource](x, y)

∂T∂xPartA(x, y) = -pi * T0_A * sin(pi * x) * sin(pi * y)
∂T∂yPartA(x, y) = pi * T0_A * cos(pi * x) * cos(pi * y)

# Exact fully developed temperature boundary at x = 0
exactFullyDevelopedT(node::Node) = exactFullyDevelopedT(node.pos.y)
exactFullyDevelopedT(y) = 
    y + 0.75 * PR * EC * Ū ^ 2.0 * (1.0 - (1.0 - 2.0 * y) ^ 4.0)

#endregion

###         ###
#   GEOMETRY  #
###         ###

#region Geometry

# Generates a vector of the x coordinates along the mesh at the node centers
meshXValues(mesh::Mesh) = 
    range(mesh.xMin + mesh.Δx / 2, mesh.xMax - mesh.Δx / 2, length=mesh.sizeX)

# Generates a vector of the y coordinates along the mesh at the node centers
meshYValues(mesh::Mesh) = 
    range(mesh.yMin + mesh.Δy / 2, mesh.yMax - mesh.Δy / 2, length=mesh.sizeY)

# Converts an index i to the corresponding 
# x-coordinate of the center of the node
iToX(indexI, mesh::Mesh) = mesh.xMin + mesh.Δx * (indexI - 0.5)

# Converts an index j to the corresponding
# y-coordinate of the center of the node
jToY(indexJ, mesh::Mesh) = mesh.yMin + mesh.Δy * (indexJ - 0.5)


# Create a cluster containing all nodes (or ghost cells) adjacent to a node
function buildCluster(mesh::Mesh, i, j)
    currentNode = mesh.nodes[j, i]
    if currentNode.pos.isXBound
        if currentNode.pos.i == 1
            leftNode = currentNode.xGhost
            rightNode = mesh.nodes[j, i + 1]
        else
            leftNode = mesh.nodes[j, i - 1]
            rightNode = currentNode.xGhost
        end
    else
        leftNode = mesh.nodes[j, i - 1]
        rightNode = mesh.nodes[j, i + 1]
    end
    if currentNode.pos.isYBound
        if currentNode.pos.j == 1
            upNode = mesh.nodes[j + 1, i]
            downNode = currentNode.yGhost
        else
            upNode = currentNode.yGhost
            downNode = mesh.nodes[j - 1, i]
        end
    else
        upNode = mesh.nodes[j + 1, i]
        downNode = mesh.nodes[j - 1, i]
    end
    # Construct the cluster around the current node
    localCluster = 
        NodeCluster(currentNode, leftNode, rightNode, upNode, downNode)
    return localCluster
end

#endregion

###                 ###
#    GHOST HANDLING   #
###                 ###

#region Ghost Handling

# Updates all ghost cell values throughout a mesh
function ghostCell!(mesh::Mesh)
    ghostCell!.(mesh.nodes)
end

# Updates all ghost cell values for a node
function ghostCell!(node::Node)
    # No ghost cells needed for non-bound nodes
    if !node.pos.isBound
        return
    end

    boundInfoT = BOUNDS["T"][node.mesh.uvTAndBoundsInfoSource]
    boundInfoU = BOUNDS["U"][node.mesh.uvTAndBoundsInfoSource]
    boundInfoV = BOUNDS["V"][node.mesh.uvTAndBoundsInfoSource]

    # Assign x-direction ghost cell
    if node.pos.i == 1
        # Left side ghost cell needed
        node.xGhost.T = boundInfoT["L"](node.mesh, node.T, node.pos.y)
        node.xGhost.u = boundInfoU["L"](node.mesh, node.u, node.pos.y)
        node.xGhost.v = boundInfoV["L"](node.mesh, node.v, node.pos.y)
    elseif node.pos.i == node.mesh.sizeX
        # Right side ghost cell needed
        node.xGhost.T = boundInfoT["R"](node.mesh, node.T, node.pos.y)
        node.xGhost.u = boundInfoU["R"](node.mesh, node.u, node.pos.y)
        node.xGhost.v = boundInfoV["R"](node.mesh, node.v, node.pos.y)
    end

    # Assign y-direction ghost cell
    if node.pos.j == 1
        # Bottom side ghost cell needed
        node.yGhost.T = boundInfoT["D"](node.mesh, node.T, node.pos.x)
        node.yGhost.u = boundInfoU["D"](node.mesh, node.u, node.pos.x)
        node.yGhost.v = boundInfoV["D"](node.mesh, node.v, node.pos.x)
    elseif node.pos.j == node.mesh.sizeY
        # Top side ghost cell needed
        node.yGhost.T = boundInfoT["U"](node.mesh, node.T, node.pos.x)
        node.yGhost.u = boundInfoU["U"](node.mesh, node.u, node.pos.x)
        node.yGhost.v = boundInfoV["U"](node.mesh, node.v, node.pos.x)
    end
end

#endregion

###                  ###
#    FLUX AND SOURCE   #
###                  ###

#region Flux and Source

### ### FLUX ### ###

# Convective flux term - can be either x or y directions
# (positive for net heat flow into node -- corresponds to RHS flux term)
convectiveFlux(velNext, TNext, velPrev, TPrev, Δ) = 
    -(velNext * TNext - velPrev * TPrev) / (2.0 * Δ)

# Diffusive flux term - can be either x or y directions
# (positive for net heat flow into node -- corresponds to RHS flux term)
diffusiveFlux(TNext, T, TPrev, Δ) = 
    (TNext - 2.0 * T + TPrev) / (RE * PR * Δ^2.0)

# Updates the net flux through a node using its surrounding nodes
# (positive for net heat flow into node 
# -- corresponds to RHS combined flux term)
function netFlux!(nodeCluster::NodeCluster)
    xConvectiveFlux = convectiveFlux(
        nodeCluster.right.u, nodeCluster.right.T, 
        nodeCluster.left.u,  nodeCluster.left.T, 
        nodeCluster.center.mesh.Δx)
    nodeCluster.center.nfxConv = xConvectiveFlux
    xDiffusiveFlux = diffusiveFlux(
        nodeCluster.right.T, nodeCluster.center.T, 
        nodeCluster.left.T,  
        nodeCluster.center.mesh.Δx)
    nodeCluster.center.nfxDiff = xDiffusiveFlux
    yConvectiveFlux = convectiveFlux(
        nodeCluster.up.v,    nodeCluster.up.T, 
        nodeCluster.down.v,  nodeCluster.down.T, 
        nodeCluster.center.mesh.Δy)
    nodeCluster.center.nfyConv = yConvectiveFlux
    yDiffusiveFlux = diffusiveFlux(
        nodeCluster.up.T,    nodeCluster.center.T, 
        nodeCluster.down.T,  nodeCluster.center.mesh.Δy)
    nodeCluster.center.nfyDiff = yDiffusiveFlux
    xNetFlux = xConvectiveFlux + xDiffusiveFlux
    yNetFlux = yConvectiveFlux + yDiffusiveFlux
    nodeCluster.center.netFlux = xNetFlux + yNetFlux
end

# Updates the net flux throughout the mesh
function netFlux!(mesh::Mesh)
    for j=1:mesh.sizeY
        for i=1:mesh.sizeX
            # Build the cluster
            localCluster = buildCluster(mesh, i, j)
            # Update the net flux
            netFlux!(localCluster)
        end
    end
end

# Heat flux throguh bottom wall
# Calculates a 'control volume average' in line with the FVM
function heatFluxThroughBottomWall(mesh::Mesh)
    TGradientAtBott = Array{Float64,1}(undef, mesh.sizeX)
    hFluxThruBottom = Array{Float64,1}(undef, mesh.sizeX)
    for i = 1:mesh.sizeX
        ghostTempBottom = mesh.nodes[1, i].yGhost.T
        cellTemp = mesh.nodes[1, i].T
        TGradientAtBott[i] = (cellTemp - ghostTempBottom) / mesh.Δy
        hFluxThruBottom[i] = - TGradientAtBott[i] / (RE * PR * mesh.Δy)
    end
    return (TGradientAtBott, hFluxThruBottom)
end

### ### EXACT FLUX ### ###

#region Flux integral split out into components for debugging

# Exact flux integral (using provided functions integrated out, for Part A)
# X diffusive component
exactXDiffusiveFlux(node::Node) = 
    exactXDiffusiveFlux(iToX(node.pos.i + 0.5, node.mesh), 
                        iToX(node.pos.i - 0.5, node.mesh), 
                        jToY(node.pos.j + 0.5, node.mesh), 
                        jToY(node.pos.j - 0.5, node.mesh)) / 
                        (node.mesh.Δx * node.mesh.Δy)
function exactXDiffusiveFlux(xR, xL, yU, yD) 
    return ( 1.0 / (RE * PR) ) * T0_A * 
            ( sin(pi * xL) - sin(pi * xR) )  * 
            ( cos(pi * yD) - cos(pi * yU) )
end

# Y diffusive component
exactYDiffusiveFlux(node::Node) = 
    exactYDiffusiveFlux(iToX(node.pos.i + 0.5, node.mesh), 
                        iToX(node.pos.i - 0.5, node.mesh), 
                        jToY(node.pos.j + 0.5, node.mesh), 
                        jToY(node.pos.j - 0.5, node.mesh)) / 
                        (node.mesh.Δx * node.mesh.Δy)
function exactYDiffusiveFlux(xR, xL, yU, yD)
    return ( 1.0 / (RE * PR) ) * T0_A * 
            ( sin(pi * xL) - sin(pi * xR) )  * 
            ( cos(pi * yD) - cos(pi * yU) )
end

# X convective component
exactXConvectiveFlux(node::Node) = 
    exactXConvectiveFlux(iToX(node.pos.i + 0.5, node.mesh),
                        iToX(node.pos.i - 0.5, node.mesh), 
                        jToY(node.pos.j + 0.5, node.mesh), 
                        jToY(node.pos.j - 0.5, node.mesh)) / 
                        (node.mesh.Δx * node.mesh.Δy)
function exactXConvectiveFlux(xR, xL, yU, yD)
    return ( T0_A / ( 2.0 * pi ) ) *
    (
        U0_A * yD * sin(2.0 * pi * xL) * cos(pi * yD) +            #1
       -U0_A * yU * sin(2.0 * pi * xL) * cos(pi * yU) +            #2
       -U0_A * yD * sin(2.0 * pi * xR) * cos(pi * yD) +            #3
        U0_A * yU * sin(2.0 * pi * xR) * cos(pi * yU) +            #4
       -(1.0 / pi) * U0_A * sin(2.0 * pi * xL) * sin(pi * yD) +    #5
        (1.0 / pi) * U0_A * sin(2.0 * pi * xR) * sin(pi * yD) +    #6
        (1.0 / pi) * U0_A * sin(2.0 * pi * xL) * sin(pi * yU) +    #11
       -(1.0 / pi) * U0_A * sin(2.0 * pi * xR) * sin(pi * yU)      #12
    )
end

# Y convective component
exactYConvectiveFlux(node::Node) = 
    exactYConvectiveFlux(iToX(node.pos.i + 0.5, node.mesh), 
                        iToX(node.pos.i - 0.5, node.mesh), 
                        jToY(node.pos.j + 0.5, node.mesh), 
                        jToY(node.pos.j - 0.5, node.mesh)) / 
                        (node.mesh.Δx * node.mesh.Δy)
function exactYConvectiveFlux(xR, xL, yU, yD)
    return ( T0_A / ( 2.0 * pi ) ) *
    (
       -(1.0 / pi) * V0_A * cos(pi * xL) * sin(2.0 * pi * yD) +    #7
        (1.0 / pi) * V0_A * cos(pi * xR) * sin(2.0 * pi * yD) +    #8
       -V0_A * xL * sin(pi * xL) * sin(2.0 * pi * yD) +            #9
        V0_A * xR * sin(pi * xR) * sin(2.0 * pi * yD) +            #10
        (1.0 / pi) * V0_A * cos(pi * xL) * sin(2.0 * pi * yU) +    #13
       -(1.0 / pi) * V0_A * cos(pi * xR) * sin(2.0 * pi * yU) +    #14
        V0_A * xL * sin(pi * xL) * sin(2.0 * pi * yU) +            #15
       -V0_A * xR * sin(pi * xR) * sin(2.0 * pi * yU)              #16
    )
end

#endregion

exactFluxIntegral(node::Node) = 
    exactFluxIntegral(node.pos.i, node.pos.j, node.mesh)
function exactFluxIntegral(i, j, mesh::Mesh)
    iR = i + 0.5
    iL = i - 0.5
    jU = j + 0.5
    jD = j - 0.5

    xR = iToX(iR, mesh)
    xL = iToX(iL, mesh)
    yU = jToY(jU, mesh)
    yD = jToY(jD, mesh)

    xDiffusive  = exactXDiffusiveFlux(xR, xL, yU, yD)
    yDiffusive  = exactYDiffusiveFlux(xR, xL, yU, yD)
    exactDiffusive = xDiffusive + yDiffusive

    xConvective = exactXConvectiveFlux(xR, xL, yU, yD)
    yConvective = exactYConvectiveFlux(xR, xL, yU, yD)
    exactConvective = xConvective + yConvective

    exactNetFlux = ( exactDiffusive + exactConvective ) / 
                    ( mesh.Δx * mesh.Δy )
    return exactNetFlux
end

# Exact flux integral formula given in Handout17_Part3_Filled
providedExactFluxIntegral(node::Node) = 
    providedExactFluxIntegral(node.pos.x, node.pos.y)
function providedExactFluxIntegral(x, y)
    -(
        U0_A * T0_A * pi * cos(2.0 * pi * x) * y * sin(pi * y) +
        V0_A * T0_A * pi * x * cos(pi * x) * cos(2.0 * pi * y) +
        2.0 * T0_A * pi ^ 2.0 * cos(pi * x) * sin(pi * y) /
        (RE * PR)
    )
end

### ### SOURCE ### ###

# Calculate the source term throughout the mesh
function sourceTerm!(mesh::Mesh)
    for j=1:mesh.sizeY
        for i=1:mesh.sizeX
            # Build the cluster
            localCluster = buildCluster(mesh, i, j)
            # Calculate the source term
            sourceTerm!(localCluster)
        end
    end
end

# Calculates the source term of a node based on its surrounding nodes
# For a constant velocity field, this only needs to be done once
# The physical origin of this term is the 
# viscous dissipation of momentum into heat
function sourceTerm!(nodeCluster::NodeCluster)
    nodeCluster.center.source = 
        (EC / RE) *
        (
            2 * (
                    ( nodeCluster.right.u - nodeCluster.left.u ) / 
                    ( 2.0 * nodeCluster.center.mesh.Δx )
                ) ^ 2.0 +
            2 * (
                    ( nodeCluster.up.v    - nodeCluster.down.v ) / 
                    ( 2.0 * nodeCluster.center.mesh.Δy )
                ) ^ 2.0 + 
            ( 
                 ( nodeCluster.right.v - nodeCluster.left.v ) / 
                 ( 2.0 * nodeCluster.center.mesh.Δx ) +
                 ( nodeCluster.up.u    - nodeCluster.down.u ) / 
                 ( 2.0 * nodeCluster.center.mesh.Δy )
            ) ^ 2.0
        )
end

### ### EXACT SOURCE ### ###

# Exact source term given in Handout17_Part3_Filled
exactSourceTerm(node::Node) = exactSourceTerm(node.pos.x, node.pos.y)
function exactSourceTerm(x, y)
    (EC / RE) * (
        2.0 * ( U0_A * pi * cos(pi * x) * y ) ^ 2.0 +
        2.0 * ( V0_A * pi * x * sin(pi * y) ) ^ 2.0 +
        (
            U0_A * sin(pi * x) +
            V0_A * cos(pi * y)
        ) ^ 2.0
    )
end

#endregion

###                  ###
#    TIME ADVANCE      #
###                  ###

#region Time Advance

# equations for elements of tri-diagonal matrix
# coeff a is an invariant property of the mesh, 
# so it is calculated during mesh initialization
rhs(Δt, netFlux, source) = Δt * ( netFlux + source)
coeffBX(Δt, Δx, u) = -Δt / (RE * PR * Δx ^ 2.0) + u / (2.0 * Δx)
coeffCX(Δt, Δx, u) = -Δt / (RE * PR * Δx ^ 2.0) - u / (2.0 * Δx)
coeffBY(Δt, Δy, v) = -Δt / (RE * PR * Δy ^ 2.0) + v / (2.0 * Δy)
coeffCY(Δt, Δy, v) = -Δt / (RE * PR * Δy ^ 2.0) - v / (2.0 * Δy)

# Updates all delta T tilde values in the mesh along constant y rows
function calcAlldTld!(mesh::Mesh)
    for j=1:mesh.sizeY
        calcdTldForLineOfConstantJ!(mesh, j)
    end
end

# Updates delta T tilde values for a single constant y row given by j
function calcdTldForLineOfConstantJ!(mesh::Mesh, j)
    # extract a 1D vector of the rhs values corresponding 
    # to row j, will go sequential in i order
    myRhs = vcat(0.0, 
                 rhs.(mesh.Δt, 
                      getfield.(mesh.nodes[j, :], :netFlux), 
                      getfield.(mesh.nodes[j, :], :source)), 
                 0.0)
    # lower diagonal is left wall ghost c value, then c values, 
    # then right wall BC[1]
    lowerDiagonal = vcat(
        coeffCX.(mesh.Δt, mesh.Δx, vcat(
            mesh.nodes[j, 1].xGhost.u, 
            getfield.(mesh.nodes[j, 1:end-1], :u))),
        BOUND_MATRIX_ROW_T["R"][1])
    # upper diagonal is left wall BC[2], then b values, 
    # then right wall ghost b value
    upperDiagonal = vcat(
        BOUND_MATRIX_ROW_T["L"][2],
        coeffBX.(mesh.Δt, mesh.Δx, vcat(
            getfield.(mesh.nodes[j, 2:end], :u),
            mesh.nodes[j, mesh.sizeX].xGhost.u)))
    # main diagonal is left wall BC[1], then a values, then right wall BC[2]
    mainDiagonal = vcat(
        BOUND_MATRIX_ROW_T["L"][1], 
        fill(mesh.aCoeffX, mesh.sizeX), 
        BOUND_MATRIX_ROW_T["R"][2])
    # by defining this as a Tridiagonal matrix type, Julia
    # will automatically use the optimized TDMA to solve it
    # when asked to linear solve with the \ operator
    fullTriDiagMatrix = Tridiagonal(lowerDiagonal, mainDiagonal, upperDiagonal)
    solveddTld = fullTriDiagMatrix \ myRhs
    # exclude the first and last elements of solveddTld because these
    # are 'ghost' dTld values which will never be used
    for node in mesh.nodes[j, :]
        node.dTld = solveddTld[2:end-1][node.pos.i]
    end
end

# Updates all delta T values in the mesh along constant x columns
# requires that calcAlldTld!() has already been executed this timestep
function calcAlldT!(mesh::Mesh)
    for i=1:mesh.sizeX
        calcdTForLinesOfConstantI!(mesh, i)
    end
end

# Update delta T values for a single constant x column given by i
function calcdTForLinesOfConstantI!(mesh::Mesh, i)
    # extract a 1D vector of the dTld values corresponding 
    # to row i, will go sequential in j order
    mydTld = vcat(0.0,
                  getfield.(mesh.nodes[:, i], :dTld),
                  0.0)
    # lower diagonal is down wall ghost c value, then c values,
    # then up wall BC[1]
    lowerDiagonal = vcat(
        coeffCY.(mesh.Δt, mesh.Δy, vcat(
            mesh.nodes[1, i].yGhost.v,
            getfield.(mesh.nodes[1:end-1, i], :v))),
        BOUND_MATRIX_ROW_T["U"][1])
    # upper diagonal is down wall BC[2], then b values,
    # then up wall ghost b value
    upperDiagonal = vcat(
        BOUND_MATRIX_ROW_T["D"][2],
        coeffBY.(mesh.Δt, mesh.Δy, vcat(
            getfield.(mesh.nodes[2:end, i], :v),
            mesh.nodes[mesh.sizeY, i].yGhost.v)))
    # main diagonal is down wall BC[1], then a values, then up wall BC[2]
    mainDiagonal = vcat(
        BOUND_MATRIX_ROW_T["D"][1], 
        fill(mesh.aCoeffY, mesh.sizeY), 
        BOUND_MATRIX_ROW_T["U"][2])
    # see note in calcdTld -- automagically uses TDMA
    fullTriDiagMatrix = Tridiagonal(lowerDiagonal, mainDiagonal, upperDiagonal)
    solveddT = fullTriDiagMatrix \ mydTld
    for node in mesh.nodes[:, i]
        node.dT = solveddT[2:end-1][node.pos.j]
    end
end

function calcNewTUsingdT!(mesh::Mesh)
    for node in mesh.nodes
        node.newT = node.T + node.dT
    end
end

function setTtoNewT!(mesh::Mesh)
    for node in mesh.nodes
        node.T = node.newT
    end
end

function runSingleTimeStep!(mesh::Mesh)
    # Ensure the most recent data is in the T variable
    setTtoNewT!(mesh)
    # Update the ghost cell values
    ghostCell!(mesh)
    # Calculate the flux and source terms
    netFlux!(mesh)
    sourceTerm!(mesh)
    # Find dTld and dT, then calculate the new T
    calcAlldTld!(mesh)
    calcAlldT!(mesh)
    calcNewTUsingdT!(mesh)
    # Log the new time to the time array
    numTimeSteps = findfirst(isequal(NaN),mesh.t)
    mesh.t[numTimeSteps] = mesh.t[numTimeSteps-1] + mesh.Δt
end

function meshChangeNorms(mesh::Mesh)
    l1MeshChangeNorm = normL1(abs.(getfield.(mesh.nodes, :dT)))
    l2MeshChangeNorm = normL2(abs.(getfield.(mesh.nodes, :dT)))
    l∞MeshChangeNorm = normL∞(abs.(getfield.(mesh.nodes, :dT)))
    return (l1MeshChangeNorm, l2MeshChangeNorm, l∞MeshChangeNorm)
end

runForTime!(mesh::Mesh, time::Float64) = runForTime!(mesh, time, false)
function runForTime!(mesh::Mesh, time::Float64, logChangeNorms::Bool)
    println("Beginning timestepping process.")
    if logChangeNorms
        L1Norms = Array{Float64, 1}(undef, MAXIMUM_TIMESTEPS)
        L2Norms = Array{Float64, 1}(undef, MAXIMUM_TIMESTEPS)
        LInfNorms = Array{Float64, 1}(undef, MAXIMUM_TIMESTEPS)
        fill!(L1Norms, NaN64)
        fill!(L2Norms, NaN64)
        fill!(LInfNorms, NaN64)
    end
    numTimeSteps = 1
    while mesh.t[numTimeSteps] < time
        if numTimeSteps >= MAXIMUM_TIMESTEPS
            println("Exceeded maximum timesteps! Aborting...")
            return
        end
        runSingleTimeStep!(mesh)
        if logChangeNorms
            (L1Norms[numTimeSteps], L2Norms[numTimeSteps], 
            LInfNorms[numTimeSteps]) = meshChangeNorms(mesh)
        end
        numTimeSteps = findfirst(isequal(NaN),mesh.t) - 1
    end
    println("Timestepping completed.")
    if logChangeNorms
        normsData = DataFrame(t = mesh.t[1:numTimeSteps-1], 
                            L1 = L1Norms[1:numTimeSteps-1], 
                            L2 = L2Norms[1:numTimeSteps-1], 
                            L∞ = LInfNorms[1:numTimeSteps-1])
        return normsData
    end
end

#endregion

###                  ###
#      POST-PROC       #
###                  ###

#region Post Processing

# Creating a string matrix of pairs of data 
# (rounds any Float64 values to 2 decimals)
cleanRepr(data::Float64) = repr(round(data; digits=2))
cleanRepr(data) = repr(data)
orderedPairs(xData, yData) = (cleanRepr.(xData)).*", ".*(cleanRepr.(yData))

# L1 norm calculation
normL1(absoluteError::Matrix{Float64}) = 
    sum(absoluteError) / length(absoluteError)
normL1(data1::Matrix{Float64}, data2::Matrix{Float64}) = 
    normL1(abs.(data1 .- data2))

# L2 norm calculation
normL2(absoluteError::Matrix{Float64}) = 
    sqrt(sum(absoluteError.^2.0) / length(absoluteError))
normL2(data1::Matrix{Float64}, data2::Matrix{Float64}) = 
    normL2(abs.(data1 .- data2))

# L∞ norm calculation
normL∞(absoluteError::Matrix{Float64}) = 
    maximum(absoluteError)
normL∞(data1::Matrix{Float64}, data2::Matrix{Float64}) = 
    normL∞(abs.(data1 .- data2))

#endregion

###                  ###
#       PLOTTING       #
###                  ###

#region Plotting

# If plotting a mesh directly, by default plots the temperature profile
@recipe f(::Type{Mesh}, mesh::Mesh) = getfield.(mesh.nodes, :T)

# Display a contour plot over the mesh region
function generateMeshContour(mesh::Mesh, fieldVar::Matrix{Float64}, 
                            title::String, clevels::Int)
    myPlot = contourf(meshXValues(mesh), 
                    meshYValues(mesh), 
                    fieldVar, 
                    levels=clevels, 
                    color=:plasma)
    xlabel!(L"x")
    ylabel!(L"y")
    title!(title)
    return myPlot
end
generateMeshContour(mesh::Mesh, fieldVar::Matrix{Float64}, title::String) = 
    generateMeshContour(mesh, fieldVar, title, 10)
generateMeshContour(mesh::Mesh, fieldVar::Matrix{Float64}) = 
    generateMeshContour(mesh, fieldVar, "", 10)

# Display a plot with discretely valued grid squares
function myMatrixPlot(mesh::Mesh, fieldVar::Matrix{Float64}, title::String,
                    xlims::Tuple{Real, Real}, ylims::Tuple{Real, Real})
    baseSize = 500
    paddingFactor = 301
    myAspectRatio = (xlims[2] - xlims[1]) / 
                    (ylims[2] - ylims[1]) / 
                    mesh.sizeX * mesh.sizeY
    numVisibleXCells = ceil( (xlims[2] - xlims[1]) / mesh.Δx )
    numVisibleYCells = ceil( (ylims[2] - ylims[1]) / mesh.Δy )
    myMarkerXSpan = (baseSize - paddingFactor) / numVisibleXCells
    myMarkerYSpan = (baseSize - paddingFactor) / numVisibleYCells
    myMarker = [(-myMarkerXSpan / 2.0, -myMarkerYSpan / 2.0), 
                ( myMarkerXSpan / 2.0, -myMarkerYSpan / 2.0), 
                ( myMarkerXSpan / 2.0,  myMarkerYSpan / 2.0), 
                (-myMarkerXSpan / 2.0,  myMarkerYSpan / 2.0)]
    markerSize = (baseSize - paddingFactor) / (2 * mesh.sizeX)
    return scatter(getfield.(getfield.(mesh.nodes, :pos),:x), 
                getfield.(getfield.(mesh.nodes, :pos),:y), 
                marker_z = fieldVar, 
                marker = Shape(myMarker), 
                markerstrokewidth = 0, 
                aspect_ratio = myAspectRatio, 
                label = false, 
                xlims=xlims, 
                ylims=ylims,
                size=(baseSize, baseSize), 
                title=title)
end

#endregion

#endregion

###################################
#         PROB. STATEMENTS        #
###################################

#region ProblemStatements

###################################
#              PART A             #
###################################

#region Part A

#region Flux error analysis plots

function convXPlots(mesh::Mesh, exactsTuple, discsTuple)
    plot1 = generateMeshContour(mesh, 
        exactsTuple[1], 
        "Exact X-Convective Flux")
    plot2 = generateMeshContour(mesh, 
        discsTuple[1], 
        "Discrete X-Convective Flux")
    display(plot(plot1, plot2))
end

function diffXPlots(mesh::Mesh, exactsTuple, discsTuple)
    plot1 = generateMeshContour(mesh, 
        exactsTuple[2], 
        "Exact X-Diffusive Flux")
    plot2 = generateMeshContour(mesh, 
        discsTuple[2], 
        "Discrete X-Diffusive Flux")
    display(plot(plot1, plot2))
end

function convYPlots(mesh::Mesh, exactsTuple, discsTuple)
    plot1 = generateMeshContour(mesh, 
        exactsTuple[3], 
        "Exact Y-Convective Flux")
    plot2 = generateMeshContour(mesh, 
        discsTuple[3], 
        "Discrete Y-Convective Flux")
    display(plot(plot1, plot2))
end

function diffYPlots(mesh::Mesh, exactsTuple, discsTuple)
    plot1 = generateMeshContour(mesh, 
        exactsTuple[4], 
        "Exact Y-Diffusive Flux")
    plot2 = generateMeshContour(mesh, 
        discsTuple[4], 
        "Discrete Y-Diffusive Flux")
    display(plot(plot1, plot2))
end

#endregion

#region Flux error analysis log messages

function logNetFluxError(netFluxErrNormL1, netFluxErrNormL2, netFluxErrNormL∞)
    println("----- NET FLUX -----")
    println("L1 error norm: ", netFluxErrNormL1)
    println("L2 error norm: ", netFluxErrNormL2)
    println("L∞ error norm: ", netFluxErrNormL∞)
end

function logXConvFluxError(fluxL1ConvX, fluxL2ConvX, fluxL∞ConvX)
    println("----- X CONVECTIVE -----")
    println("L1 error norm: ", fluxL1ConvX)
    println("L2 error norm: ", fluxL2ConvX)
    println("L∞ error norm: ", fluxL∞ConvX)
end

function logXDiffFluxError(fluxL1DiffX, fluxL2DiffX, fluxL∞DiffX)
    println("----- X DIFFUSIVE  -----")
    println("L1 error norm: ", fluxL1DiffX)
    println("L2 error norm: ", fluxL2DiffX)
    println("L∞ error norm: ", fluxL∞DiffX)
end

function logYConvFluxError(fluxL1ConvY, fluxL2ConvY, fluxL∞ConvY)
    println("----- Y CONVECTIVE -----")
    println("L1 error norm: ", fluxL1ConvY)
    println("L2 error norm: ", fluxL2ConvY)
    println("L∞ error norm: ", fluxL∞ConvY)
end

function logYDiffFluxError(fluxL1DiffY, fluxL2DiffY, fluxL∞DiffY)
    println("----- Y DIFFUSIVE  -----")
    println("L1 error norm: ", fluxL1DiffY)
    println("L2 error norm: ", fluxL2DiffY)
    println("L∞ error norm: ", fluxL∞DiffY)
end

#endregion

function partA(meshSize::Tuple{Int64, Int64})
    println("--------------------")
    println("-      PART A      -")
    println("--------------------")

    # Mesh generation
    myMesh = Mesh(meshSize[1], meshSize[2], "partA")

    # Ghost cell updating
    ghostCell!(myMesh)

    # Net flux updating
    netFlux!(myMesh)

    # Exact net flux calculation
    exactNetFlux = providedExactFluxIntegral.(myMesh.nodes)

    # Data harvesting
    fluxData = getfield.(myMesh.nodes, :netFlux)

    plot1 = generateMeshContour(myMesh, exactNetFlux, "Exact Flux")
    plot2 = generateMeshContour(myMesh, fluxData, "Discrete Flux")
    display(plot(plot1, plot2))

    println("Success. Plot output sent to REPL.")
    println("--------------------")
end

#endregion

###################################
#              PART B             #
###################################

#region Part B

# Each of the sizes given must each be double the previous
# for the order of accuracy calculation to be correct
function partB(meshSize::Vector{Tuple{Int64, Int64}})
    println("--------------------")
    println("-      PART B      -")
    println("--------------------")

    lastL2Norm = nothing
    
    for sz in meshSize
        # Mesh generation
        myMesh = Mesh(sz[1], sz[2], "partA")
        
        # Ghost cell updating
        ghostCell!(myMesh)
        
        # Net flux updating
        netFlux!(myMesh)
        
        # Exact net flux calculation
        exactNetFlux = providedExactFluxIntegral.(myMesh.nodes)
        
        # Data harvesting
        fluxData = getfield.(myMesh.nodes, :netFlux)
        
        # L2 norm calculation
        netFluxErrNormL2 = normL2(fluxData, exactNetFlux)
        
        # Output
        println("Mesh size: ", myMesh.sizeX, "x", myMesh.sizeY)
        println("L2 norm: ", round(netFluxErrNormL2; sigdigits=4))
        # Estimate order of accuracy
        if lastL2Norm !== nothing
            estOrdAcc = log(lastL2Norm / netFluxErrNormL2) / log(2)
            println("Est. order of accuracy: ", round(estOrdAcc; sigdigits=4))
        end
        println("--------------------")

        lastL2Norm = netFluxErrNormL2
    end
end
    
#endregion

###################################
#              PART C             #
###################################

#region Part C

function partC(meshSize::Vector{Tuple{Int64, Int64}})
    println("--------------------")
    println("-      PART C      -")
    println("--------------------")

    lastL2Norm = nothing

    for sz in meshSize
        # Mesh generation
        myMesh = Mesh(sz[1], sz[2], "partA")

        # Ghost cell updating
        ghostCell!(myMesh)

        # Net flux updating
        netFlux!(myMesh)

        # Source term updating
        sourceTerm!(myMesh)

        # Exact source term calculation
        myExactSourceTerm = exactSourceTerm.(myMesh.nodes)

        # Data harvesting
        sourceData = getfield.(myMesh.nodes, :source)

        # Calculate L2 norm
        errorNormL2SourceTerm = normL2(sourceData, myExactSourceTerm)   

        # Output
        println("Mesh size: ", myMesh.sizeX, "x", myMesh.sizeY)
        println("L2 norm: ", round(errorNormL2SourceTerm; sigdigits=4))
        # Estimate order of accuracy
        if lastL2Norm !== nothing
            estOrdAcc = log(lastL2Norm / errorNormL2SourceTerm) / log(2)
            println("Est. order of accuracy: ", round(estOrdAcc; sigdigits=4))
        end
        println("--------------------")
        lastL2Norm = errorNormL2SourceTerm
    end
end

#endregion

###################################
#              PART D             #
###################################

#region Part D

function partD_noOutputRequired()
    # A single iteration of timestepping - for testing purposes
    myMesh = Mesh()
    ghostCell!(myMesh)
    netFlux!(myMesh)
    sourceTerm!(myMesh)
    calcAlldTld!(myMesh)
    calcAlldT!(myMesh)
    calcNewTUsingdT!(myMesh)
    oldTValues = getfield.(myMesh.nodes, :T)
    newTValues = getfield.(myMesh.nodes, :newT)
    oldTValuesTable = DataFrame(Tables.table(oldTValues))
    newTValuesTable = DataFrame(Tables.table(newTValues))
    println(oldTValuesTable)
    println(newTValuesTable)

    plot1 = generateMeshContour(myMesh, oldTValues, "Old T Values")
    plot2 = generateMeshContour(myMesh, newTValues, "New T Values")
    display(plot(plot1, plot2))
end

#endregion

###################################
#              PART E             #
###################################

#region Part E

function partE()
    println("--------------------")
    println("-      PART E      -")
    println("--------------------")

    timeGoal = 200.0
    myMesh = Mesh(25, 10, "fullyDeveloped")
    normsData = runForTime!(myMesh, timeGoal, true)
    normsPlot = plot(normsData.t, 
                    [normsData.L1 normsData.L2 normsData.L∞], 
                    title="Change Norms For Timestepping",
                label=["L1" "L2" "L∞"])
    xaxis!("time")
    yaxis!("Error norm", :log10)
    display(normsPlot)

    finalTProfile = getfield.(myMesh.nodes, :T)
    exactFullDevelopT = exactFullyDevelopedT.(myMesh.nodes)

    plot1 = generateMeshContour(myMesh, 
        finalTProfile, "Temp Profile At t = "*repr(timeGoal))
    plot2 = generateMeshContour(myMesh, 
        exactFullDevelopT, "Exact Fully Developed\nT Profile")
    display(plot(plot1, plot2))

    l2NormInProfile = normL2(exactFullDevelopT, finalTProfile)
    println("L2 Norm of T Profile at t = "*
        repr(timeGoal)*
        " vs exact: ", 
        round(l2NormInProfile; sigdigits=4))

    println("--------------------")
end

#endregion

###################################
#              PART F             #
###################################

#region Part F

function partF(meshSize::Vector{Tuple{Int64, Int64}})
    println("--------------------")
    println("-      PART F      -")
    println("--------------------")

    timeGoal = 200.0
    lastL2Norm = nothing

    for sz in meshSize
        # Mesh Generation
        myMesh = Mesh(sz[1], sz[2], "fullyDeveloped")

        # Execute timestepping on mesh
        runForTime!(myMesh, timeGoal, false)

        # Extract final temperature profiles
        finalTProfile = getfield.(myMesh.nodes, :T)
        exactFullDevelopT = exactFullyDevelopedT.(myMesh.nodes)

        # Calculate L2 norm at the target time
        l2NormInProfile = normL2(exactFullDevelopT, finalTProfile)

        # Output
        println("Mesh size: ", myMesh.sizeX, "x", myMesh.sizeY,
            ", Time goal: ", timeGoal)
        println("L2 norm: ", round(l2NormInProfile; sigdigits=4))
        # Estimate order of accuracy
        if lastL2Norm !== nothing
            estOrdAcc = log(lastL2Norm / l2NormInProfile) / log(2)
            println("Est. order of accuracy: ", round(estOrdAcc; sigdigits=4))
        end

        lastL2Norm = l2NormInProfile
        println("--------------------")
    end
end

#endregion

###################################
#              PART G             #
###################################

#region Part G

function partG()
    println("--------------------")
    println("-      PART G      -")
    println("--------------------")

    # Problem setup
    timeGoal = 200.0
    myMesh = Mesh(25, 10, "fullyDeveloped")

    # Run the mesh and plot the convergence
    normsData = runForTime!(myMesh, timeGoal, true)
    normsPlot = plot(normsData.t, 
                    [normsData.L1 normsData.L2 normsData.L∞], 
                    title="Evidence of Grid Convergence",
                label=["L1" "L2" "L∞"])
    xaxis!("time")
    yaxis!("Error norm", :log10)
    display(normsPlot)

    # Extract final temp grad and heat flux data
    (tempGradientBot, heatFluxThruBot) =
        heatFluxThroughBottomWall(myMesh)

    # Get the grid x coordinates
    myMeshXVals = meshXValues(myMesh)

    # Plot the temp grad and heat flux
    tempGradPlot = plot(myMeshXVals, tempGradientBot, 
                        title="Temperature Gradient\nat Bottom Wall",
                        xlabel="x", ylabel="Temp. Gradient")
    heatFluxPlot = plot(myMeshXVals, heatFluxThruBot,
                        title="Heat Flux Through\nBottom Wall\n(Upwards)",
                        xlabel="x", ylabel="Heat Flux")
    display(plot(tempGradPlot, heatFluxPlot))

    # Get the initial and fully developed values and output fully dev
    entranceTempGrad = tempGradientBot[1]
    entranceHeatFlux = heatFluxThruBot[1]
    fullDevTempGrad = tempGradientBot[end]
    fullDevHeatFlux = heatFluxThruBot[end]

    println("Fully developed value for T gradient: ", 
        round(fullDevTempGrad; sigdigits=4))
    println("Fully developed value for heat flux: ", 
        round(fullDevHeatFlux; sigdigits=4))

    # Calculate the entrance length using a linear interpolation
    unachievedTGrad = fullDevTempGrad - entranceTempGrad
    unachievedHFlux = fullDevHeatFlux - entranceHeatFlux
    
    thresholdTGrad = entranceTempGrad + 0.9 * unachievedTGrad
    thresholdHFlux = entranceHeatFlux + 0.9 * unachievedHFlux
    
    pastNinetyPercentTGradIndex = 
        findfirst(abs.(tempGradientBot) .>= abs(thresholdTGrad))
    pastNinetyPercentHFluxIndex = 
        findfirst(abs.(heatFluxThruBot) .>= abs(thresholdHFlux))

    TGradN = tempGradientBot[pastNinetyPercentTGradIndex]
    TGradNm1 = tempGradientBot[pastNinetyPercentTGradIndex - 1]
    xTGradN = myMeshXVals[pastNinetyPercentTGradIndex]
    xTGradNm1 = myMeshXVals[pastNinetyPercentTGradIndex - 1]

    HFluxN = heatFluxThruBot[pastNinetyPercentHFluxIndex]
    HFluxNm1 = heatFluxThruBot[pastNinetyPercentHFluxIndex - 1]
    xHFluxN = myMeshXVals[pastNinetyPercentHFluxIndex]
    xHFluxNm1 = myMeshXVals[pastNinetyPercentHFluxIndex - 1]

    entrLengthTGrad = (xTGradN - xTGradNm1) / (TGradN - TGradNm1) *
        (thresholdTGrad - TGradN) + xTGradN
    entrLengthHFlux = (xHFluxN - xHFluxNm1) / (HFluxN - HFluxNm1) *
        (thresholdHFlux - HFluxN) + xHFluxN

    # Output the entrance length
    println("Thermal entrance length based on T gradient: ", 
        round(entrLengthTGrad; sigdigits=4))
    println("Thermal entrance length based on heat flux: ", 
        round(entrLengthHFlux; sigdigits=4))

    println("--------------------")
end

#endregion

#endregion

### Option to run individual problem statements
## Simply uncomment the desired lines below

#partA((80,80))
#partB([(20,20),(40,40),(80,80),(160,160)])
#partC([(20,20),(40,40),(80,80),(160,160)])
#partE()
#partF([(25,10), (50,20), (100,40), (200,80)])
#partG()

end