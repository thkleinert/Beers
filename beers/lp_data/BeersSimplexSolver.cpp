// The factory hook of the engine's simplex solver implementation
// (see BeersSimplexSolver.h)
// Available under the MIT License; see LICENSE.
#include "beers/lp_data/BeersSimplexSolver.h"

namespace {
// Constant-initialised with the engine's factory: it holds before any
// dynamic initialisation, so no solve can run without it.
BeersSimplexFactory registered_factory = &createBeersSimplex;
}  // namespace

void setBeersSimplexFactory(BeersSimplexFactory factory) {
  registered_factory = factory;
}

BeersSimplexFactory beersSimplexFactory() { return registered_factory; }
