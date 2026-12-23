"""
    min_allocated([n::Int = 5,] f, args...; kw...)

Warm up `f(args...; kw...)` once, then measure `@allocated f(args...; kw...)` `n` times
(`n >= 1`) and return the minimum byte count. Measuring behind a function barrier avoids
global-scope boxing, and taking the minimum over warm readings filters sporadic runtime or
cross-thread allocation spikes.
"""
@noinline function min_allocated(n::Int, f::F, args...; kw...) where {F}
    n >= 1 || throw(ArgumentError("min_allocated requires n >= 1, got $n"))
    f(args...; kw...)
    bytes = typemax(Int)
    for _ in 1:n
        bytes = min(bytes, @allocated f(args...; kw...))
    end
    return bytes
end
min_allocated(f::F, args...; kw...) where {F} = min_allocated(5, f, args...; kw...)
