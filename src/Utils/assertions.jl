# convenience functions to (de)activate assertions
#
# NOTE: All submodules and package extensions share the switch of `LazySets`. For this, they need to
# import both `@assert` and `are_assertions_enabled` (used by `@assert`) from `LazySets`. This is
# also required if they only use `@validate`, which expands to `@assert`.
function activate_assertions()
    return ReachabilityBase.Assertions.activate_assertions(LazySets)
end

function deactivate_assertions()
    return ReachabilityBase.Assertions.deactivate_assertions(LazySets)
end
