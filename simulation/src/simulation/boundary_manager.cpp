#include "boundary_manager.h"
#include "../storage/field_variable.h"

BoundaryManager::BoundaryManager(std::shared_ptr<Discretization> discretization,
                                 std::shared_ptr<Partitioning> partitioning,
                                 Settings *settings)
    : discretization_(discretization), partitioning_(partitioning),
      settings_(settings) {}

// =============================================================================
// Public Methods
// =============================================================================

void BoundaryManager::setBoundaryConditionsVelocity() {
  // Apply inhomogeneous Dirichlet boundary conditions
  // to the velocity u and v fields based on settings

  // The boundary conditions are only applied to the bounds of
  // the subdomain which correspond to the domain boundaries

  // Apply each boundary side separately for parallel control
  if (partitioning_->ownPartitionContainsTopBoundary()) {
    applyTopBoundaryU();
    applyTopBoundaryV();
  }

  if (partitioning_->ownPartitionContainsBottomBoundary()) {
    applyBottomBoundaryU();
    applyBottomBoundaryV();
  }

  if (partitioning_->ownPartitionContainsLeftBoundary()) {
    applyLeftBoundaryU();
    applyLeftBoundaryV();
  }

  if (partitioning_->ownPartitionContainsRightBoundary()) {
    applyRightBoundaryU();
    applyRightBoundaryV();
  }

  // Apply obstacle boundary conditions
  applyObstacleBoundaries();
}

void BoundaryManager::setBoundaryConditionsTemperature() {
  // Apply boundary conditions to the temperature field
  FieldVariable &T = discretization_->T();

  if (partitioning_->ownPartitionContainsTopBoundary()) {
    for (int i = discretization_->TIBegin() - 1;
         i <= discretization_->TIEnd() + 1; ++i) {
      if (settings_->temperatureNeumannTop) {
        // Neumann: dT/dy = 0 => T(ghost) = T(inner)
        T.at(i, discretization_->TJEnd() + 1) =
            T.at(i, discretization_->TJEnd());
      } else {
        // Dirichlet: T(ghost) = 2*T_bc - T(inner)
        T.at(i, discretization_->TJEnd() + 1) =
            (2 * settings_->temperatureBcTop -
             T.at(i, discretization_->TJEnd()));
      }
    }
  }

  if (partitioning_->ownPartitionContainsBottomBoundary()) {
    for (int i = discretization_->TIBegin() - 1;
         i <= discretization_->TIEnd() + 1; ++i) {
      if (settings_->temperatureNeumannBottom) {
        // Neumann: dT/dy = 0
        T.at(i, discretization_->TJBegin() - 1) =
            T.at(i, discretization_->TJBegin());
      } else {
        // Dirichlet
        T.at(i, discretization_->TJBegin() - 1) =
            (2 * settings_->temperatureBcBottom -
             T.at(i, discretization_->TJBegin()));
      }
    }
  }

  if (partitioning_->ownPartitionContainsLeftBoundary()) {
    for (int j = discretization_->TJBegin() - 1;
         j <= discretization_->TJEnd() + 1; ++j) {
      if (settings_->temperatureNeumannLeft) {
        // Neumann: dT/dx = 0
        T.at(discretization_->TIBegin() - 1, j) =
            T.at(discretization_->TIBegin(), j);
      } else {
        // Dirichlet
        T.at(discretization_->TIBegin() - 1, j) =
            (2 * settings_->temperatureBcLeft -
             T.at(discretization_->TIBegin(), j));
      }
    }
  }

  if (partitioning_->ownPartitionContainsRightBoundary()) {
    for (int j = discretization_->TJBegin() - 1;
         j <= discretization_->TJEnd() + 1; ++j) {
      if (settings_->temperatureNeumannRight) {
        // Neumann: dT/dx = 0
        T.at(discretization_->TIEnd() + 1, j) =
            T.at(discretization_->TIEnd(), j);
      } else {
        // Dirichlet
        T.at(discretization_->TIEnd() + 1, j) =
            (2 * settings_->temperatureBcRight -
             T.at(discretization_->TIEnd(), j));
      }
    }
  }
}

void BoundaryManager::setBoundaryConditionsFG() {
  // Override boundary values of F and G to guarantee
  // Neumann BC for the pressure Poisson equation.

  // The boundary conditions are only applied to the bounds of
  // the subdomain which correspond to the domain boundaries

  // Apply each boundary side separately for parallel control
  applyTopBoundaryF();
  applyTopBoundaryG();

  applyBottomBoundaryF();
  applyBottomBoundaryG();

  applyLeftBoundaryF();
  applyLeftBoundaryG();

  applyRightBoundaryF();
  applyRightBoundaryG();
}

// =============================================================================
// Private Methods - Velocity Boundary Conditions (u, v)
// =============================================================================

void BoundaryManager::applyTopBoundaryU() {
  FieldVariable &u = discretization_->u();

  for (int i = discretization_->uIBegin() - 1;
       i <= discretization_->uIEnd() + 1; ++i) {

    if (settings_->velocityNeumannTop) {
      // Neumann BC: du/dy = 0 (free slip condition)
      // Copy from interior: u(i, end+1) = u(i, end)
      u.at(i, discretization_->uJEnd() + 1) = u.at(i, discretization_->uJEnd());
    } else {
      // Dirichlet BC: NOSLIP wall
      // u(i,end + 1) = 2*u_tbc - u(i,end)
      const std::array<double, 2> &dirichletBcTop = settings_->dirichletBcTop;
      u.at(i, discretization_->uJEnd() + 1) =
          (2 * dirichletBcTop[0] - u.at(i, discretization_->uJEnd()));
    }
  }
}

void BoundaryManager::applyBottomBoundaryU() {
  FieldVariable &u = discretization_->u();

  for (int i = discretization_->uIBegin() - 1;
       i <= discretization_->uIEnd() + 1; ++i) {

    if (settings_->velocityNeumannBottom) {
      // Neumann BC: du/dy = 0 (free slip condition)
      // Copy from interior: u(i, begin-1) = u(i, begin)
      u.at(i, discretization_->uJBegin() - 1) =
          u.at(i, discretization_->uJBegin());
    } else {
      // Dirichlet BC: NOSLIP wall
      // u(i,begin - 1) = 2*u_bbc - u(i,begin)
      const std::array<double, 2> &dirichletBcBottom =
          settings_->dirichletBcBottom;
      u.at(i, discretization_->uJBegin() - 1) =
          (2 * dirichletBcBottom[0] - u.at(i, discretization_->uJBegin()));
    }
  }
}

void BoundaryManager::applyTopBoundaryV() {
  FieldVariable &v = discretization_->v();

  for (int i = discretization_->vIBegin() - 1;
       i <= discretization_->vIEnd() + 1; ++i) {

    if (settings_->velocityNeumannTop) {
      // Neumann BC: set v at boundary with outflow condition
      v.at(i, discretization_->vJEnd()) = v.at(i, discretization_->vJEnd() - 1);
    } else {
      // Dirichlet BC: NOSLIP wall
      const std::array<double, 2> &dirichletBcTop = settings_->dirichletBcTop;
      v.at(i, discretization_->vJEnd()) = dirichletBcTop[1];
    }
  }
}

void BoundaryManager::applyBottomBoundaryV() {
  FieldVariable &v = discretization_->v();

  for (int i = discretization_->vIBegin() - 1;
       i <= discretization_->vIEnd() + 1; ++i) {

    if (settings_->velocityNeumannBottom) {
      // Neumann BC: set v at boundary with outflow condition
      v.at(i, discretization_->vJBegin() - 1) =
          v.at(i, discretization_->vJBegin());
    } else {
      // Dirichlet BC: NOSLIP wall
      const std::array<double, 2> &dirichletBcBottom =
          settings_->dirichletBcBottom;
      v.at(i, discretization_->vJBegin() - 1) = dirichletBcBottom[1];
    }
  }
}

void BoundaryManager::applyLeftBoundaryU() {
  FieldVariable &u = discretization_->u();

  for (int j = discretization_->uJBegin() - 1;
       j <= discretization_->uJEnd() + 1; ++j) {

    if (settings_->velocityNeumannLeft) {
      // Neumann BC: du/dx = 0 (outflow/symmetry condition)
      // Copy velocity from interior: u(begin, j) = u(begin+1, j)
      u.at(discretization_->uIBegin() - 1, j) =
          u.at(discretization_->uIBegin(), j);
    } else {
      // Dirichlet BC: prescribed inflow velocity
      // Left boundary: u(0, j) = u_lbc
      const std::array<double, 2> &dirichletBcLeft = settings_->dirichletBcLeft;
      u.at(discretization_->uIBegin() - 1, j) = dirichletBcLeft[0];
    }
  }
}

void BoundaryManager::applyRightBoundaryU() {
  FieldVariable &u = discretization_->u();

  // We start and end in the indices of the ghost cells to
  // prioritize the left-right boundary conditions over the corners
  for (int j = discretization_->uJBegin() - 1;
       j <= discretization_->uJEnd() + 1; ++j) {

    if (settings_->velocityNeumannRight) {
      // Neumann BC: du/dx = 0 (outflow condition)
      // Copy velocity from interior: u(end, j) = u(end-1, j)
      u.at(discretization_->uIEnd(), j) = u.at(discretization_->uIEnd() - 1, j);
    } else {
      // Dirichlet BC: prescribed velocity at boundary
      // u(end, j) = u_rbc & u(end + 1, j) = u_rbc
      const std::array<double, 2> &dirichletBcRight =
          settings_->dirichletBcRight;
      u.at(discretization_->uIEnd(), j) = dirichletBcRight[0];
    }
  }
}

void BoundaryManager::applyLeftBoundaryV() {
  FieldVariable &v = discretization_->v();

  for (int j = discretization_->vJBegin() - 1;
       j <= discretization_->vJEnd() + 1; ++j) {

    if (settings_->velocityNeumannLeft) {
      // Neumann BC: dv/dx = 0 (outflow/symmetry condition)
      // Copy velocity from interior: v(begin-1, j) = v(begin, j)
      v.at(discretization_->vIBegin() - 1, j) =
          v.at(discretization_->vIBegin(), j);
    } else {
      // Dirichlet BC: prescribed inflow velocity
      // Left boundary: v(-1, j) = 2 * v_lbc - v(0,j)
      const std::array<double, 2> &dirichletBcLeft = settings_->dirichletBcLeft;
      v.at(discretization_->vIBegin() - 1, j) =
          2 * dirichletBcLeft[1] - v.at(discretization_->vIBegin(), j);
    }
  }
}

void BoundaryManager::applyRightBoundaryV() {
  FieldVariable &v = discretization_->v();

  for (int j = discretization_->vJBegin() - 1;
       j <= discretization_->vJEnd() + 1; ++j) {

    if (settings_->velocityNeumannRight) {
      // Neumann BC: dv/dx = 0 (outflow condition)
      // Copy velocity from interior: v(end+1, j) = v(end, j)
      v.at(discretization_->vIEnd() + 1, j) = v.at(discretization_->vIEnd(), j);
    } else {
      // Dirichlet BC: prescribed velocity at boundary
      // v(end + 1, j) = 2 * v_BC - v(end, j)
      const std::array<double, 2> &dirichletBcRight =
          settings_->dirichletBcRight;
      v.at(discretization_->vIEnd() + 1, j) =
          2 * dirichletBcRight[1] - v.at(discretization_->vIEnd(), j);
    }
  }
}

// =============================================================================
// Private Methods - Intermediate Velocity Boundary Conditions (F, G)
// =============================================================================

void BoundaryManager::applyTopBoundaryF() {
  FieldVariable &f = discretization_->f();
  const FieldVariable &u = discretization_->u();

  for (int i = discretization_->fIBegin() - 1;
       i <= discretization_->fIEnd() + 1; ++i) {
    // F's boundary condition is derived from the Neumann BC for p:
    // f(i,jmax + 1) = u(i,jmax + 1)
    f.at(i, discretization_->fJEnd() + 1) =
        u.at(i, discretization_->fJEnd() + 1);
  }
}

void BoundaryManager::applyBottomBoundaryF() {
  FieldVariable &f = discretization_->f();
  const FieldVariable &u = discretization_->u();

  for (int i = discretization_->fIBegin() - 1;
       i <= discretization_->fIEnd() + 1; ++i) {
    // F's boundary condition is derived from the Neumann BC for p:
    // f(i, 0) = u(i, 0)
    f.at(i, discretization_->fJBegin() - 1) =
        u.at(i, discretization_->fJBegin() - 1);
  }
}

void BoundaryManager::applyTopBoundaryG() {
  FieldVariable &g = discretization_->g();
  const FieldVariable &v = discretization_->v();

  for (int i = discretization_->gIBegin() - 1;
       i <= discretization_->gIEnd() + 1; ++i) {
    // G's boundary condition is derived from the Neumann BC for p:
    // g(i, jmax) = v(i, jmax)
    g.at(i, discretization_->gJEnd()) = v.at(i, discretization_->gJEnd());
  }
}

void BoundaryManager::applyBottomBoundaryG() {
  FieldVariable &g = discretization_->g();
  const FieldVariable &v = discretization_->v();

  for (int i = discretization_->gIBegin() - 1;
       i <= discretization_->gIEnd() + 1; ++i) {
    // G's boundary condition is derived from the Neumann BC for p:
    // g(i, 0) = v(i, 0)
    g.at(i, discretization_->gJBegin() - 1) =
        v.at(i, discretization_->gJBegin() - 1);
  }
}

void BoundaryManager::applyLeftBoundaryF() {
  FieldVariable &f = discretization_->f();
  const FieldVariable &u = discretization_->u();

  // We start and end in the indices of the ghost cells to
  // prioritize the left-right boundary conditions over the corners
  for (int j = discretization_->fJBegin() - 1;
       j <= discretization_->fJEnd() + 1; ++j) {
    // F's boundary condition is derived from the Neumann BC for p:
    // f(0, j) = u(0, j)
    f.at(discretization_->fIBegin() - 1, j) =
        u.at(discretization_->fIBegin() - 1, j);
  }
}

void BoundaryManager::applyRightBoundaryF() {
  FieldVariable &f = discretization_->f();
  const FieldVariable &u = discretization_->u();

  // We start and end in the indices of the ghost cells to
  // prioritize the left-right boundary conditions over the corners
  for (int j = discretization_->fJBegin() - 1;
       j <= discretization_->fJEnd() + 1; ++j) {
    // F's boundary condition is derived from the Neumann BC for p:
    // f(imax, j) = u(imax, j)
    f.at(discretization_->fIEnd(), j) = u.at(discretization_->fIEnd(), j);
  }
}

void BoundaryManager::applyLeftBoundaryG() {
  FieldVariable &g = discretization_->g();
  const FieldVariable &v = discretization_->v();

  // We start and end in the indices of the ghost cells to
  // prioritize the left-right boundary conditions over the corners
  for (int j = discretization_->gJBegin() - 1;
       j <= discretization_->gJEnd() + 1; ++j) {
    // G's boundary condition is derived from the Neumann BC for p:
    // g(0, j) = v(0, j)
    g.at(discretization_->gIBegin() - 1, j) =
        v.at(discretization_->gIBegin() - 1, j);
  }
}

void BoundaryManager::applyRightBoundaryG() {
  FieldVariable &g = discretization_->g();
  const FieldVariable &v = discretization_->v();

  // We start and end in the indices of the ghost cells to
  // prioritize the left-right boundary conditions over the corners
  for (int j = discretization_->gJBegin() - 1;
       j <= discretization_->gJEnd() + 1; ++j) {
    // G's boundary condition is derived from the Neumann BC for p:
    // g(imax + 1, j) = v(imax + 1, j)
    g.at(discretization_->gIEnd() + 1, j) =
        v.at(discretization_->gIEnd() + 1, j);
  }
}

// ==================================================================================
// Obstacle Boundary Conditions
// ==================================================================================

// Apply NOSLIP boundary conditions on all obstacle surfaces
// Based on Kapitel 7 formulas (page 63)
void BoundaryManager::applyObstacleBoundaries() {
  FieldVariable &u = discretization_->u();
  FieldVariable &v = discretization_->v();
  FieldVariable &p = discretization_->p();
  FieldVariable &F = discretization_->f();
  FieldVariable &G = discretization_->g();

  // Loop through all cells in the domain
  for (int i = discretization_->pIBegin(); i <= discretization_->pIEnd(); ++i) {
    for (int j = discretization_->pJBegin(); j <= discretization_->pJEnd();
         ++j) {

      // Skip if this is not an obstacle cell
      if (!discretization_->isObstacleCell(i, j))
        continue;

      // Zero out velocities on faces shared with other obstacle cells
      // (Internal)
      if (i < discretization_->uIEnd() &&
          discretization_->isObstacleCell(i + 1, j)) {
        u.at(i, j) = 0.0;
      }
      if (j < discretization_->vJEnd() &&
          discretization_->isObstacleCell(i, j + 1)) {
        v.at(i, j) = 0.0;
      }

      // For each obstacle cell, check which neighbors are fluid and apply BCs

      // Check top neighbor (fluid above)
      if (j + 1 <= discretization_->pJEnd() &&
          discretization_->isFluidCell(i, j + 1)) {
        // Top surface of obstacle - fluid above at (i, j+1)
        u.at(i, j) = -u.at(i,
                           j + 1); // NOSLIP for u, to annihilate the velocity
                                   // at the boundary
        v.at(i, j) = 0.0;          // v at boundary, set to 0.
        F.at(i, j) = u.at(i, j);   // Set F from u
        G.at(i, j) = v.at(i, j);   // Set G from v
      }

      // Check bottom neighbor (fluid below)
      if (j - 1 >= discretization_->pJBegin() &&
          discretization_->isFluidCell(i, j - 1)) {
        // Bottom surface of obstacle - fluid below at (i, j-1)
        u.at(i, j) = -u.at(i,
                           j - 1); // NOSLIP for u, to annihilate the velocity
                                   // at the boundary
        v.at(i, j - 1) = 0.0;      // v at boundary (below), set to 0
        // Pressure BC handled in pressure solver
        F.at(i, j) = u.at(i, j);         // Set F from u
        G.at(i, j - 1) = v.at(i, j - 1); // Set G from v
      }

      // Check right neighbor (fluid to the right)
      if (i + 1 <= discretization_->pIEnd() &&
          discretization_->isFluidCell(i + 1, j)) {
        // Right surface of obstacle - fluid right at (i+1, j)
        u.at(i, j) = 0.0; // u at boundary, set to 0
        v.at(i, j) = -v.at(
            i + 1,
            j); // NOSLIP for v. To annihilate the velocity at the boundary
        // Pressure BC handled in pressure solver
        F.at(i, j) = u.at(i, j); // Set F from u
        G.at(i, j) = v.at(i, j); // Set G from v
      }

      // Check left neighbor (fluid to the left)
      if (i - 1 >= discretization_->pIBegin() &&
          discretization_->isFluidCell(i - 1, j)) {
        // Left surface of obstacle - fluid left at (i-1, j)
        u.at(i - 1, j) = 0.0; // u at boundary (left), set to 0
        v.at(i, j) = -v.at(
            i - 1,
            j); // NOSLIP for v, to annihilate the velocity at the boundary
        // Pressure BC handled in pressure solver
        F.at(i - 1, j) = u.at(i - 1, j); // Set F from u
        G.at(i, j) = v.at(i, j);         // Set G from v
      }

      // Treat corners separately

      // Check if top and right neighbors are fluid cells
      if (j + 1 <= discretization_->pJEnd() &&
          discretization_->isFluidCell(i, j + 1) &&
          i + 1 <= discretization_->pIEnd() &&
          discretization_->isFluidCell(i + 1, j)) {
        // Top-right corner of obstacle - fluid above at (i, j+1) and fluid
        // right at (i+1, j)
        u.at(i, j) = 0.0;        // u at boundary, set to 0.
        v.at(i, j) = 0.0;        // v at boundary, set to 0.
        F.at(i, j) = u.at(i, j); // Set F from u
        G.at(i, j) = v.at(i, j); // Set G from v
      }

      // Check if bottom and right neighbors are fluid cells
      if (j - 1 >= discretization_->pJBegin() &&
          discretization_->isFluidCell(i, j - 1) &&
          i + 1 <= discretization_->pIEnd() &&
          discretization_->isFluidCell(i + 1, j)) {
        // Bottom-right corner of obstacle - fluid below at (i, j-1) and fluid
        // right at (i+1, j)
        u.at(i, j) = 0.0;                // u at boundary, set to 0.
        v.at(i, j - 1) = 0.0;            // v at boundary, set to 0.
        F.at(i, j) = u.at(i, j);         // Set F from u
        G.at(i, j - 1) = v.at(i, j - 1); // Set G from v
      }

      // Check if top and left neighbors are fluid cells
      if (j + 1 <= discretization_->pJEnd() &&
          discretization_->isFluidCell(i, j + 1) &&
          i - 1 >= discretization_->pIBegin() &&
          discretization_->isFluidCell(i - 1, j)) {
        // Top-left corner of obstacle - fluid above at (i, j+1) and fluid
        // left at (i-1, j)
        u.at(i - 1, j) = 0.0;            // u at boundary, set to 0.
        v.at(i, j) = 0.0;                // v at boundary, set to 0.
        F.at(i - 1, j) = u.at(i - 1, j); // Set F from u
        G.at(i, j) = v.at(i, j);         // Set G from v
      }

      // Check if bottom and left neighbors are fluid cells
      if (j - 1 >= discretization_->pJBegin() &&
          discretization_->isFluidCell(i, j - 1) &&
          i - 1 >= discretization_->pIBegin() &&
          discretization_->isFluidCell(i - 1, j)) {
        // Bottom-left corner of obstacle - fluid below at (i, j-1) and fluid
        // left at (i-1, j)
        u.at(i - 1, j) = 0.0;            // u at boundary, set to 0.
        v.at(i, j - 1) = 0.0;            // v at boundary, set to 0.
        F.at(i - 1, j) = u.at(i - 1, j); // Set F from u
        G.at(i, j - 1) = v.at(i, j - 1); // Set G from v
      }
    }
  }
}
