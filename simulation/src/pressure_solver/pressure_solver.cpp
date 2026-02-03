#include "pressure_solver.h"
#include "../settings/settings.h"
#include <cmath>
#include <iostream>
#include <ostream>

/* This file implements the PressureSolver class, which is a specific
   implementation of the PressureSolver interface using the Gauss-Seidel
   iterative method to solve the pressure Poisson equation in a numerical
   simulation framework.
*/

// solve pressure equation until convergence
void PressureSolver::solvePressureEquation() {
  int iteration = 0;
  res_ = 1000.0; // Initialize with a large residual
#ifndef NDEBUG
  std::cout << "\tStarting pressure solver..." << std::endl;
#endif

  setBoundaryConditions();

  while (!solutionHasConverged() && iteration < max_iterations_) {
    calcPressureIter();
    dataExchanger_->exchange(discretization_->p());
    setBoundaryConditions();
    calcRes();
    iteration++;

#ifndef NDEBUG
    if (iteration % 1000 == 0) {
      std::cout << "\t\tIteration " << iteration << ": residual = " << res_
                << std::endl;
    }
#endif
  }
#ifndef NDEBUG
  if (solutionHasConverged()) {
    std::cout << "\tPressure solver converged in " << iteration
              << " iterations." << std::endl;
  } else {
    std::cout << "\tPressure solver did not converge in " << max_iterations_
              << " iterations. Residual: " << res_ << std::endl;
  }
#endif
}

void PressureSolver::calcRes() {
  double localResidual = 0.0;

  auto cellSize = discretization_->cellSize();
  const double dx = cellSize[0];
  const double dy = cellSize[1];
  const double idx2 = 1.0 / (dx * dx);
  const double idy2 = 1.0 / (dy * dy);

  const int Nx = discretization_->gridSize()[0];
  const int Ny = discretization_->gridSize()[1];

  FieldVariable &p = discretization_->p();
  const FieldVariable &rhs = discretization_->rhs();

  for (int i = discretization_->pIBegin(); i <= discretization_->pIEnd(); i++) {
    for (int j = discretization_->pJBegin(); j <= discretization_->pJEnd();
         j++) {
      if (!discretization_->isFluidCell(i, j)) {
        continue;
      }
      double laplacian =
          ((p.at(i + 1, j) - 2 * p.at(i, j) + p.at(i - 1, j)) * idx2 +
           (p.at(i, j + 1) - 2 * p.at(i, j) + p.at(i, j - 1)) * idy2);
      double diff = std::fabs(laplacian - rhs.at(i, j));
      localResidual += (diff * diff);
    }
  }

  localResidual /= (Nx * Ny);

  // obtain total residual from all ranks
  res_ = dataExchanger_->getResidual(localResidual);
}

// check for convergence
bool PressureSolver::solutionHasConverged() {
  // Assuming the res_ measure has been updated during the
  // last iteration
  return (res_ <= convergence_tol_ * convergence_tol_);
}

// Method to apply/set boundary conditions for the pressure field
void PressureSolver::setBoundaryConditions() {
  if (partitioning_->ownPartitionContainsBottomBoundary()) {
    setBoundaryConditionsBottom();
  }
  if (partitioning_->ownPartitionContainsTopBoundary()) {
    setBoundaryConditionsTop();
  }
  if (partitioning_->ownPartitionContainsLeftBoundary()) {
    setBoundaryConditionsLeft();
  }
  if (partitioning_->ownPartitionContainsRightBoundary()) {
    setBoundaryConditionsRight();
  }

  // Apply obstacle boundary conditions (always, if obstacles exist)
  setObstacleBoundaryConditions();
}

// Apply bottom boundary conditions
void PressureSolver::setBoundaryConditionsBottom() {
  FieldVariable &pressure_field = discretization_->p();

  // Bottom boundary: p(i,0) = p(i,1)
  for (int i = discretization_->pIBegin(); i <= discretization_->pIEnd(); i++) {
    pressure_field.at(i, discretization_->pJBegin() - 1) =
        pressure_field.at(i, discretization_->pJBegin());
  }
}

// Apply top boundary conditions
void PressureSolver::setBoundaryConditionsTop() {
  FieldVariable &pressure_field = discretization_->p();

  // Top boundary: p(i,jmax + 1) = p(i,jmax)
  for (int i = discretization_->pIBegin(); i <= discretization_->pIEnd(); i++) {
    pressure_field.at(i, discretization_->pJEnd() + 1) =
        pressure_field.at(i, discretization_->pJEnd());
  }
}

// Apply left boundary conditions
void PressureSolver::setBoundaryConditionsLeft() {
  FieldVariable &pressure_field = discretization_->p();

  // Left boundary: p(0,j) = p(1,j)
  for (int j = discretization_->pJBegin() - 1;
       j <= discretization_->pJEnd() + 1; j++) {
    pressure_field.at(discretization_->pIBegin() - 1, j) =
        pressure_field.at(discretization_->pIBegin(), j);
  }
}

// Apply right boundary conditions
void PressureSolver::setBoundaryConditionsRight() {
  FieldVariable &pressure_field = discretization_->p();

  // Right boundary
  for (int j = discretization_->pJBegin() - 1;
       j <= discretization_->pJEnd() + 1; j++) {

    // Check settings for outflow condition (neumannRight for velocity ->
    // Dirichlet for pressure)
    if (settings_->velocityNeumannRight) {
      // Dirichlet BC: p = 0 at boundary
      // p(imax + 1, j) = -p(imax, j) implies p_boundary = 0
      pressure_field.at(discretization_->pIEnd() + 1, j) =
          -pressure_field.at(discretization_->pIEnd(), j);
    } else {
      // Neumann BC: dp/dx = 0
      // p(imax + 1,j) = p(imax,j)
      pressure_field.at(discretization_->pIEnd() + 1, j) =
          pressure_field.at(discretization_->pIEnd(), j);
    }
  }
}

// Apply obstacle boundary conditions for pressure
void PressureSolver::setObstacleBoundaryConditions() {
  FieldVariable &p = discretization_->p();

  // Loop through all cells in the domain
  for (int i = discretization_->pIBegin(); i <= discretization_->pIEnd(); ++i) {
    for (int j = discretization_->pJBegin(); j <= discretization_->pJEnd();
         ++j) {

      // Only process obstacle cells
      if (!discretization_->isObstacleCell(i, j))
        continue;

      // Count fluid neighbors and store their positions
      int fluidNeighborCount = 0;
      double pressureSum = 0.0;

      // Check all four neighbors
      if (j + 1 <= discretization_->pJEnd() &&
          discretization_->isFluidCell(i, j + 1)) {
        fluidNeighborCount++;
        pressureSum += p.at(i, j + 1);
      }
      if (j - 1 >= discretization_->pJBegin() &&
          discretization_->isFluidCell(i, j - 1)) {
        fluidNeighborCount++;
        pressureSum += p.at(i, j - 1);
      }
      if (i + 1 <= discretization_->pIEnd() &&
          discretization_->isFluidCell(i + 1, j)) {
        fluidNeighborCount++;
        pressureSum += p.at(i + 1, j);
      }
      if (i - 1 >= discretization_->pIBegin() &&
          discretization_->isFluidCell(i - 1, j)) {
        fluidNeighborCount++;
        pressureSum += p.at(i - 1, j);
      }

      // Apply Neumann BC based on number of fluid neighbors
      if (fluidNeighborCount == 1) {
        // Plain wall: single adjacent fluid cell
        p.at(i, j) =
            pressureSum; // pressureSum contains the single neighbor value
      } else if (fluidNeighborCount == 2) {
        // Corner: average of two adjacent fluid cells
        p.at(i, j) = pressureSum / 2.0;
      } else if (fluidNeighborCount > 2) {
        // More than 2 neighbors shouldn't happen for obstacles attached to
        // walls but handle it by averaging all neighbors
        p.at(i, j) = pressureSum / fluidNeighborCount;
      }
      // If fluidNeighborCount == 0, obstacle is completely surrounded - keep
      // current p value
    }
  }
}
