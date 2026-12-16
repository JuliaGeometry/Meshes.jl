# ------------------------------------------------------------------
# Licensed under the MIT License. See LICENSE in the project root.
# ------------------------------------------------------------------

"""
    Erode(δ=1m)

Morphological erosion with radius `δ`.

Returns `nothing` when no area is left, and drops
the elements of a domain that have no area left.
"""
struct Erode{ℒ<:Len} <: GeometricTransform
  δ::ℒ
  function Erode(δ::ℒ) where {ℒ<:Len}
    ispositive(δ) || throw(ArgumentError("erosion radius must be positive"))
    new{float(ℒ)}(δ)
  end
end

Erode(δ) = Erode(aslen(δ))

Erode() = Erode(1.0u"m")

parameters(t::Erode) = (; δ=t.δ)

apply(::Erode, ::Point) = nothing, nothing

apply(transform::Erode, box::Box) = apply(transform, aspoly(box))

function apply(transform::Erode, ball::Ball)
  δ = transform.δ
  c = center(ball)
  r = radius(ball) - δ
  (ispositive(r) ? aspoly(Ball(c, r)) : nothing), nothing
end

apply(::Erode, ::Chain) = nothing, nothing

apply(transform::Erode, poly::Polygon) = _erode(poly, transform.δ), nothing

function apply(transform::Erode, multi::Multi)
  eroded = if paramdim(multi) < 2
    nothing
  else
    united = reduce(∪, parent(multi))
    _erode(united, transform.δ)
  end
  eroded, nothing
end

function apply(transform::Erode, dom::Domain)
  geoms = filter(!isnothing, [transform(g) for g in dom])
  (isempty(geoms) ? nothing : GeometrySet(geoms)), nothing
end

_erode(g, δ) = setdiff(g, Dilate(δ)(boundary(g)))
