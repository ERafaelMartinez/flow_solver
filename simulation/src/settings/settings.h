#pragma once

#include <array>
#include <iostream>
#include <vector>

/** All settings that parametrize a simulation run.
 */
struct Settings {
  std::array<int, 2> nCells;          //< number of cells in x and y direction
  std::array<double, 2> physicalSize; //< physical size of the domain

  double re = 1000;       //< reynolds number
  double pr = 0.71;       //< prandtl number
  double endTime = 10.0;  //< end time of the simulation
  double tau = 0.5;       //< safety factor for time step width
  double maximumDt = 0.1; //< maximum time step width
  double beta = 1.0;      //< thermal expansion coefficient

  std::array<double, 2> g = {0., 0.}; //< external forces

  bool useDonorCell = false; //< if the donor cell scheme schould be used
  double alpha = 0.5;        //< factor for donor-cell scheme

  std::array<double, 2>
      dirichletBcBottom; //< prescribed values of u,v at bottom of domain
  std::array<double, 2>
      dirichletBcTop; //< prescribed values of u,v at top of domain
  std::array<double, 2>
      dirichletBcLeft; //< prescribed values of u,v at left of domain
  std::array<double, 2>
      dirichletBcRight; //< prescribed values of u,v at right of domain

  double temperatureBcBottom; //< prescribed temperature at bottom of domain
  double temperatureBcTop;    //< prescribed temperature at top of domain
  double temperatureBcLeft;   //< prescribed temperature at left of domain
  double temperatureBcRight;  //< prescribed temperature at right of domain

  std::string pressureSolver =
      "SOR"; //< which pressure solver to use, "GaussSeidel" or "SOR"

  double omega = 1.0;    //< overrelaxation factor
  double epsilon = 1e-5; //< tolerance for the residual in the pressure solver
  int maximumNumberOfIterations =
      1e5; //< maximum number of iterations in the solver

  // Obstacle configuration
  std::vector<int> obstacleAttachment; //< binary encoding for obstacle
                                       //attachment (0=bottom, 1=top)
  std::vector<double>
      obstaclePositionX; //< x-position for each obstacle (in physical units)
  int obstacleThicknessCells =
      2; //< thickness of obstacles in cells (applies to all)
  double obstacleLength = 0.375; //< length of obstacles as fraction of domain
                                 //width (applies to all)

  /// @brief writes a string representation into the output stream
  friend std::ostream &operator<<(std::ostream &os, const Settings &s);
};

class SettingsParser {
public:
  //! parse a text file with settings, each line contains "<parameterName> =
  //! <value>"
  Settings loadFromFile(std::string filename);

private:
  void parseParameter(Settings &settings, std::string parameter_name,
                      std::string value);
};