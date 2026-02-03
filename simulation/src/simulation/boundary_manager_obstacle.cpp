// Obstacle boundary condition implementation
// This file contains the implementation of obstacle boundary conditions
// based on the formulas from Kapitel 7

#include "../storage/field_variable.h"
#include "boundary_manager.h"

void BoundaryManager::applyObstacleBoundaries() {
  // Apply NOSLIP boundary conditions on all obstacle surfaces
  // Based on Kapitel 7 formulas (page 63)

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

      // For each obstacle cell, check which neighbors are fluid and apply BCs

      // Check top neighbor (fluid above)
      if (j + 1 <= discretization_->pJEnd() &&
          discretization_->isFluidCell(i, j + 1)) {
        // Top surface of obstacle - fluid above at (i, j+1)
        u.at(i, j) = -u.at(i, j + 1); // NOSLIP for u, to annihilate the velocity at the boundary
        v.at(i, j) = 0.0;             // v at boundary, set to 0. 
        p.at(i, j) = p.at(i, j + 1);  // Neumann BC. TODO: move to pressure solver to apply after each iteration (SOR, Red-Black SOR)
        F.at(i, j) = u.at(i, j);      // Set F from u
        G.at(i, j) = v.at(i, j);      // Set G from v
      }

      // Check bottom neighbor (fluid below)
      if (j - 1 >= discretization_->pJBegin() &&
          discretization_->isFluidCell(i, j - 1)) {
        // Bottom surface of obstacle - fluid below at (i, j-1)
        u.at(i, j) = -u.at(i, j - 1);    // NOSLIP for u, to annihilate the velocity at the boundary
        v.at(i, j - 1) = 0.0;            // v at boundary (below), set to 0. 
        p.at(i, j) = p.at(i, j - 1);     // Neumann BC. TODO: move to pressure solver to apply after each iteration (SOR, Red-Black SOR)
        F.at(i, j) = u.at(i, j);         // Set F from u
        G.at(i, j - 1) = v.at(i, j - 1); // Set G from v. 
      }

      // Check right neighbor (fluid to the right)
      if (i + 1 <= discretization_->pIEnd() &&
          discretization_->isFluidCell(i + 1, j)) {
        // Right surface of obstacle - fluid right at (i+1, j)
        u.at(i, j) = 0.0;             // u at boundary, set to 0. 
        v.at(i, j) = -v.at(i + 1, j); // NOSLIP for v. To annihilate the velocity at the boundary
        p.at(i, j) = p.at(i + 1, j);  // Neumann BC. TODO: move to pressure solver to apply after each iteration (SOR, Red-Black SOR)
        F.at(i, j) = u.at(i, j);      // Set F from u
        G.at(i, j) = v.at(i, j);      // Set G from v
      }

      // Check left neighbor (fluid to the left)
      if (i - 1 >= discretization_->pIBegin() &&
          discretization_->isFluidCell(i - 1, j)) {
        // Left surface of obstacle - fluid left at (i-1, j)
        u.at(i - 1, j) = 0.0;            // u at boundary (left), set to 0
        v.at(i, j) = -v.at(i - 1, j);    // NOSLIP for v, to annihilate the velocity at the boundary
        p.at(i, j) = p.at(i - 1, j);     // Neumann BC. TODO: move to pressure solver to apply after each iteration (SOR, Red-Black SOR)
        F.at(i - 1, j) = u.at(i - 1, j); // Set F from u
        G.at(i, j) = v.at(i, j);         // Set G from v
      }

      // Treat corners separately
      

      // Check if top and right neighbors are fluid cells
      if (j + 1 <= discretization_->pJEnd() &&
          discretization_->isFluidCell(i, j + 1) &&
          i + 1 <= discretization_->pIEnd() &&
          discretization_->isFluidCell(i + 1, j)) {
        // Top-right corner of obstacle - fluid above at (i, j+1) and fluid right at (i+1, j)
        u.at(i, j) = 0.0;             // u at boundary, set to 0. 
        v.at(i, j) = 0.0;             // v at boundary, set to 0. 
        p.at(i, j) = p.at(i, j + 1);  // Neumann BC. TODO: move to pressure solver to apply after each iteration (SOR, Red-Black SOR)
        F.at(i, j) = u.at(i, j);      // Set F from u
        G.at(i, j) = v.at(i, j);      // Set G from v
      }

      // Check if bottom and right neighbors are fluid cells
      if (j - 1 >= discretization_->pJBegin() &&
          discretization_->isFluidCell(i, j - 1) &&
          i + 1 <= discretization_->pIEnd() &&
          discretization_->isFluidCell(i + 1, j)) {
        // Bottom-right corner of obstacle - fluid below at (i, j-1) and fluid right at (i+1, j)
        u.at(i, j) = 0.0;             // u at boundary, set to 0. 
        v.at(i, j - 1) = 0.0;             // v at boundary, set to 0. 
        p.at(i, j) = p.at(i, j - 1);  // Neumann BC. TODO: move to pressure solver to apply after each iteration (SOR, Red-Black SOR)
        F.at(i, j) = u.at(i, j);      // Set F from u
        G.at(i, j - 1) = v.at(i, j - 1);      // Set G from v
      }

      // Check if top and left neighbors are fluid cells
      if (j + 1 <= discretization_->pJEnd() &&
          discretization_->isFluidCell(i, j + 1) &&
          i - 1 >= discretization_->pIBegin() &&
          discretization_->isFluidCell(i - 1, j)) {
        // Top-left corner of obstacle - fluid above at (i, j+1) and fluid left at (i-1, j)
        u.at(i - 1, j) = 0.0;             // u at boundary, set to 0. 
        v.at(i, j) = 0.0;             // v at boundary, set to 0. 
        p.at(i, j) = p.at(i, j + 1);  // Neumann BC. TODO: move to pressure solver to apply after each iteration (SOR, Red-Black SOR)
        F.at(i - 1, j) = u.at(i - 1, j);      // Set F from u
        G.at(i, j) = v.at(i, j);      // Set G from v
      }

      // Check if bottom and left neighbors are fluid cells
      if (j - 1 >= discretization_->pJBegin() &&
          discretization_->isFluidCell(i, j - 1) &&
          i - 1 >= discretization_->pIBegin() &&
          discretization_->isFluidCell(i - 1, j)) {
        // Bottom-left corner of obstacle - fluid below at (i, j-1) and fluid left at (i-1, j)
        u.at(i - 1, j) = 0.0;             // u at boundary, set to 0. 
        v.at(i, j - 1) = 0.0;             // v at boundary, set to 0. 
        p.at(i, j) = p.at(i, j - 1);  // Neumann BC. TODO: move to pressure solver to apply after each iteration (SOR, Red-Black SOR)
        F.at(i - 1, j) = u.at(i - 1, j);      // Set F from u
        G.at(i, j - 1) = v.at(i, j - 1);      // Set G from v
      }
    }
  }
}
