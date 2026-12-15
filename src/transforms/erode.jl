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

apply(transform::Erode, box::Box) = apply(transform, aspoly(box))

function apply(transform::Erode, ball::Ball)
  δ = transform.δ
  r = radius(ball) - δ
  ispositive(r) || return nothing, nothing
  aspoly(Ball(center(ball), r)), nothing
end

apply(transform::Erode, poly::Polygon) = _erode(poly, transform.δ), nothing

# members are merged first, so that a shared edge is not eroded
apply(transform::Erode, multi::Multi) = _erode(reduce(∪, parent(multi)), transform.δ), nothing

function apply(transform::Erode, dom::Domain)
  geoms = filter(!isnothing, [transform(g) for g in dom])
  (isempty(geoms) ? nothing : GeometrySet(geoms)), nothing
end

_erode(geom, δ) = setdiff(geom, Dilate(δ)(boundary(geom)))
