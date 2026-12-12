"""
# Extended help

    center(S::Singleton)

### Output

The unique element of the singleton.
"""
function center(S::Singleton)
    return S.element
end
