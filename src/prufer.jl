# Prüfer sequences → labeled trees ↔ integer sequences of length n−2
#
# Note: "labeled" here means **all vertices** carry labels 1..n, not just the leaves.
# Phylogenetic trees (Newick format) name only their leaves, therefore a labeling for
# the internal vertices has to be supplied first, which is what `net_to_adj` does.
#
# Key rule: vertex v appears in the sequence deg(v) − 1 times.
#   Appearing 0 times ⟺ v is a leaf. This single rule is both what encode produces and what decode relies on.
#
# Complexity: the algorithm is O(n) in both directions, via a forward-only pointer
#   (see `_next_leaf!`). The obvious implementation rescans for the smallest leaf at
#   every step and is O(n²); the pointer removes that without a heap or any extra
#   structure. `prufer_decode` then sorts the edge list before returning it, which
#   costs O(n log n).


"""
    _next_leaf!(deg, ptr, just_dropped) -> (leaf, ptr)

Shared step for both directions. `deg[v] == 1` marks a vertex that still needs exactly
one edge, i.e. a leaf of what is left; `deg[v] == 0` marks one already attached.

`just_dropped` is the vertex whose degree was decremented by the step that has just
finished. If it has become a leaf and sits **behind** the pointer, it is the next one to
go, so just take it and leave the pointer alone. Otherwise advance the pointer to the next leaf.

The pointer only ever moves forward, so the scanning costs O(n) over a whole run rather
than O(n) per step, which would come to O(n²).
"""
@inline function _next_leaf!(deg::Vector{Int}, ptr::Int, just_dropped::Int)
    if deg[just_dropped] == 1 && just_dropped < ptr
        return just_dropped, ptr
    end
    n = length(deg)
    ptr += 1
    while ptr <= n && deg[ptr] != 1
        ptr += 1
    end
    return ptr, ptr
end


"""
    prufer_encode(adj) -> Vector{Int}

Encode a tree on n labeled vertices as a sequence of length n−2.

Algorithm: repeat n−2 times — take the smallest-labeled leaf v, append v's only
surviving neighbour to the sequence, and remove v. Runs in O(n); see `_next_leaf!`.

# Example
```jldoctest
julia> adj = PhyloClustering.edges_to_adj([(1,4),(2,4),(3,4),(4,5),(5,6)], 6);

julia> prufer_encode(adj)
4-element Vector{Int64}:
 4
 4
 4
 5
```
"""
function prufer_encode(adj::Vector{Vector{Int}})
    n = length(adj)
    n >= 2 || throw(ArgumentError("requires at least 2 vertices"))
    n == 2 && return Int[]

    # Do not touch the caller's adj. deg[v] == 0 means removed.
    deg = length.(adj)
    seq = Vector{Int}(undef, n - 2)

    ptr = 1
    while ptr <= n && deg[ptr] != 1
        ptr += 1
    end
    ptr <= n || error("no leaf found: input is not a tree")
    leaf = ptr

    for k in 1:(n - 2)
        # A leaf has exactly one surviving neighbour. Each vertex is removed once, so each adjacency list is walked once.
        nb = 0
        for u in adj[leaf]
            if deg[u] > 0
                nb = u
                break
            end
        end
        nb == 0 && error("leaf has no neighbour: input is not a tree")

        seq[k] = nb
        deg[leaf] = 0                       # removed
        deg[nb] -= 1                        # nb lost a neighbour; it may be a leaf now
        leaf, ptr = _next_leaf!(deg, ptr, nb)
    end

    return seq
end


"""
    prufer_decode(seq, n) -> Vector{Tuple{Int,Int}}

Decode a Prüfer sequence of length n-2 into a tree on n labeled vertices, as a
sorted edge list with u < v in each (u, v).

Give vertex v degree 1 + (times it appears in seq), then read seq left to right,
joining each entry to the lowest-numbered vertex of degree one. Two such vertices
are left at the end; they take the last edge.

O(n) (see `_next_leaf!`), plus O(n log n) to sort the edge list.

The map is surjective, so this doubles as a uniform random tree generator:
`prufer_decode(rand(1:n, n-2), n)`.
"""
function prufer_decode(seq::Vector{Int}, n::Int)
    length(seq) == n - 2 || throw(ArgumentError("sequence length must be n−2"))
    all(x -> 1 <= x <= n, seq) || throw(ArgumentError("sequence entries must be in 1..n"))
    n >= 2 || throw(ArgumentError("requires at least 2 vertices"))
    n == 2 && return [(1, 2)]

    deg = ones(Int, n)
    for x in seq
        deg[x] += 1
    end

    edges = Vector{Tuple{Int,Int}}()
    sizehint!(edges, n - 1)

    ptr = 1
    while deg[ptr] != 1
        ptr += 1
    end
    leaf = ptr

    for x in seq
        push!(edges, minmax(leaf, x))
        deg[leaf] = 0                       # attached and out of the running
        deg[x] -= 1                         # x used up one of the edges it needed
        leaf, ptr = _next_leaf!(deg, ptr, x)
    end

    # The sequence is exhausted; exactly two vertices still need an edge.
    rest = findall(==(1), deg)
    length(rest) == 2 || error("not exactly 2 vertices left: this should not happen")
    push!(edges, (rest[1], rest[2]))

    return sort(edges)
end

"""
    prufer_encode(tree::HybridNetwork) -> Vector{Int}

Encode a phylogenetic tree, by way of [`net_to_adj`](@ref).

An unrooted binary tree on n leaves has 2n−2 vertices, so the sequence has length
2n−4. Unlike the labeled-tree case this map is injective but **not** surjective:
nothing in a sequence forces the internal vertices to degree 3 or the leaf labels
to degree 1, so `prufer_decode` is not its inverse.
"""
prufer_encode(tree::HybridNetwork) = prufer_encode(net_to_adj(tree))


# TODO Characterise the image on leaf-labeled trees.
#      The degree condition is easy: a valid sequence uses only internal labels,
#      each exactly twice. At n = 6 that is 2520 sequences against 105 trees — a
#      factor of 24 = (n-2)!, one for each way of permuting the internal labels.
#      net_to_adj's canonical labeling picks one out of each 24. What is open is
#      how to recognise that one without decoding first.
