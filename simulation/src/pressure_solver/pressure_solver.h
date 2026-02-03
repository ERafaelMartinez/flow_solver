#pragma once

// In this file, we define the PressureSolver class interface
#include "../communication/exchanger.h"
#include "../discretization/discretization.h"
#include "../partitioning/partitioning.h"
#include <memory>

struct Settings;

/* This class defines the interface for pressure solvers in the numerical
   simulation framework. It optionally receives as input a discretization scheme
   derived from SystemDiscretization and provides methods to set the
   discretization and solve the pressure equation accordingly.
*/
class PressureSolver {
public:
  // Constructor
  PressureSolver(std::shared_ptr<Discretization> discretization,
                 std::shared_ptr<Partitioning> partitioning,
                 double convergence_tol, int max_iterations,
                 const Settings *settings)
      : discretization_(discretization), partitioning_(partitioning),
        convergence_tol_(convergence_tol), max_iterations_(max_iterations),
        settings_(settings) {
    dataExchanger_ = std::make_shared<DataExchanger>(partitioning_);
  }

  virtual ~PressureSolver() {}

  /**
   * @brief Calculate the pressure for one iteration.
   *
   * This is a pure virtual method that must be implemented by derived classes.
   * It performs the pressure calculation for a single iteration step.
   */
  virtual void calcPressureIter() = 0;

  /**
   * @brief Perform multiple iterations until convergence.
   *
   * This method iteratively solves the pressure equation until the solution
   * converges or the maximum number of iterations is reached.
   */
  void solvePressureEquation();

  void calcRes();

  /**
   * @brief Check if the solution has converged.
   *
   * This method evaluates whether the solution meets the convergence criteria.
   * @return True if the solution has converged, false otherwise.
   */
  bool solutionHasConverged();

  /**
   * @brief Set the boundary conditions for the pressure field.
   *
   * This method applies the appropriate homogeneous Neumann boundary conditions
   * to the pressure field in the discretization by calling the individual
   * boundary methods.
   */
  void setBoundaryConditions();

  /**
   * @brief Set the bottom boundary conditions for the pressure field.
   *
   * Applies Neumann boundary condition: p(i,0) = p(i,1)
   */
  void setBoundaryConditionsBottom();

  /**
   * @brief Set the top boundary conditions for the pressure field.
   *
   * Applies Neumann boundary condition: p(i,jmax+1) = p(i,jmax)
   */
  void setBoundaryConditionsTop();

  /**
   * @brief Set the left boundary conditions for the pressure field.
   *
   * Applies Neumann boundary condition: p(0,j) = p(1,j)
   */
  void setBoundaryConditionsLeft();

  /**
   * @brief Set the right boundary conditions for the pressure field.
   *
   * Applies Neumann boundary condition: p(imax+1,j) = p(imax,j)
   */
  void setBoundaryConditionsRight();

  /**
   * @brief Set obstacle boundary conditions for the pressure field.
   *
   * Applies Neumann boundary conditions at obstacle surfaces:
   * - Plain wall: p(obstacle) = p(adjacent_fluid)
   * - Corner: p(obstacle) = average of adjacent fluid cells
   */
  void setObstacleBoundaryConditions();

protected:
  std::shared_ptr<Discretization> discretization_;
  std::shared_ptr<Partitioning> partitioning_;
  std::shared_ptr<DataExchanger> dataExchanger_;
  double res_; // Residual measure for convergence check, has to be
               // calculated/updated in calcPressureIter
  double convergence_tol_;
  int max_iterations_;
  const Settings *settings_;
};
