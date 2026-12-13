# `Beers::run()`

`Beers::run()` has evolved a great deal since it was first created to
"solve" the LP in the `BeersLp` instance `Beers::lp_`. As well as
solving more problem classes, and using more solvers, features have
been added inelegantly. The simplicity of having a single
`Beers::run()` method, with different features obscured within it will
be replaced by multiple, nested, "solve" methods which are explicit in
their features and very much simpler.

The only refactoring came when the multiple objective code was added:
`Beers::optimizeModel()` inherited the content of `Beers::run()` so
that a single call to`Beers::run()` could perform multiple
optimizations.

Other developments that have been implemented inelegantly are

### Actioning file options via `Beers::run()`

As [#2269](https://github.com/ERGO-Code/HiGHS/issues/2269)
highlighted, users of `cvxpy` can only execute `Beers::run()`, so the
following actions are performed in `Beers::run()`

- Read from a solution and/or basis file
- Write out the model
- Write out the solution and/or basis file. 

Writing out the presolved model is not one of them.

These "HiGHS files" actions must only be performed at the "top level"
of `Beers::run()`, and this is acheived by caching the file options in
the `Beers` class and clearing them from options_ so that they aren't
applied at lower level calls to `Beers::run()`. They are then restored
before returning from `Beers::run()`.

### Performing user scaling

User objective and/or bound scaling is performed before assessing
whether there is excessive problem data and suggesting user objective
and bound scaling. These user scaling actions must only be performed
at the "top level" of `Beers::run()`, and this is acheived by caching
the user scaling options in the `Beers` class and clearing them from
options_ so that they aren't applied at lower level calls to
`Beers::run()`. If user scaling has been applied in a call to
`Beers::run()`, it is unapplied and the option values restored before
returning from `Beers::run()`.

### Applying "mods"

The `BeersLp` class contains data values and structures that cannot be handled explicitly by the solvers.

- If a variable has an excessivly large objective cost, this is
  interpreted as being infinte, and handled in
  `Beers::handleInfCost()` by fixing the variable at its lower or
  upper bound (when finite) according to the sign of the cost and the
  sense of the optimization, and zeroing the cost. After solving the
  problem, the cost and bounds must be restored.

- If a variable is of type `BeersVarType::kSemiContinuous` or
  `BeersVarType::kSemiInteger`, it is assessed in
  `assessSemiVariables` (in `BeersLpUtils.cpp`) before reformulation
  in `withoutSemiVariables` (in `BeersLpUtils.cpp`)

  - If it is not strictly "semi" it is set to`BeersVarType::kContinuous` or `BeersVarType::kInteger`
  - If its lower bound is not positive, it is deemed to be illegal
  - If its upper bound is larger than `kMaxSemiVariableUpper` then,
    depending on the lower bound, if it is possible to reformulate it the
    upper bound is set to `kMaxSemiVariableUpper` (it is said to be "tightened". 
    Otherwise, it is deemed to be illegal

These modifications are currently performed in `Beers::run()`, with
very careful code to ensure that they are removed before returning
from `Beers::run()`.

With the plan to allow indicator constraints and SOS as generalised
disjunctive forms that will be reformulated, the handling of "mods"
needs to be refactored!

## Refactoring

The inelegance of `Beers::run()` (and `Beers::optimizeModel()`) was
exposed by
[\#2635](https://github.com/ERGO-Code/HiGHS/issues/2635). Both methods
need to be refactored. Firstly, `Beers::run()` must be refactored into
the following set of nested methods. By calling the appropriate
method, there is no need to "hide" option settings by caching and then
clearing their value. 

Refactoring `Beers::optimizeModel()` is trickier. There needs to be a
method where any "mods" are made, so that at the level below the
problem defined by the `BeersModel` class (without semi-variables) is
solved.

### `Beers::run`

This "outer" layer contains the "HiGHS files" actions and user scaling

### `Beers::optimizeBeers()`

The next layer applies any "mods" to the `BeersModel` class, and calls
`Beers::optimizeModel()`.

### `Beers::optimizeModel()`

The next layer should just optimize what's in the `BeersModel` (without semi-variables)

## Observations

- Refactoring `Beers::optimizeModel()` is tricky, so is is temporarily
  renamed `Beers::calledOptimizeModel()`, and `Beers::optimizeModel()`
  is a temporary intermediate method to facilitate this is.

- The most obvious place where `Beers::run()` was called at a "lower
  level" is in the MIP solver. Since there are no "upper level"
  actions to be performed, it can call `Beers::optimizeModel()`. To
  emphasise that just an LP is being solved, `Beers::optimizeLp()` has
  been created. This is currently a call to `Beers::optimizeModel()`

## ToDo

- Write out the presolved model in `Beers::run()`

- Move the "mods" to `Beers::optimizeBeers()`
