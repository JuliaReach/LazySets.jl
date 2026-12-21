"""
# Extended help

    translate!(B::Ball2, v::AbstractVector)

### Algorithm

We add the vector to the center of the ball.
"""
@validate function translate!(B::Ball2, v::AbstractVector)
    c = B.center
    c .+= v
    return B
end
