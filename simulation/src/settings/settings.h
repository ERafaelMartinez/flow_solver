#pragma once

#include <array>
#include <iostream>
#include <vector>

/** All settings that parametrize a simulation run.
 */
struct Settings {
  std::array<int, 2> nCells;          //< number of cells in x and y direction
  std::array<double, 2> physicalSize; //< physical size of the domain

  double re = 100;        //< reynolds number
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

  std::string simulationName =
      "sim_out"; //< name of the simulation (used for output folder)

  // Obstacle configuration
  std::vector<int> obstacleAttachment; //< binary encoding for obstacle
                                       // attachment (0=bottom, 1=top)
  std::vector<double>
      obstaclePositionX; //< x-position for each obstacle (in physical units)
  int obstacleThicknessCells =
      2; //< thickness of obstacles in cells (applies to all)
  double obstacleLength = 0.375; //< length of obstacles as fraction of domain
                                 // width (applies to all)

  // Heat Source configuration
  std::vector<double> heatSourceHeight;      //< relative y-position (0..1)
  std::vector<int> heatSourceThickness;      //< thickness in cells
  std::vector<double> heatSourceTemperature; //< temperature value

  double initialTemperature = 0.0; //< initial temperature of the fluid

  // Obstacle Visualization
  double obstacleTemperature =
      0.0; //< Temperature to assign to obstacle cells for visualization

  // Boundary condition types for velocities (false=Dirichlet, true=Neumann)
  // Note: Pressure always uses Neumann BC at domain boundaries
  bool velocityNeumannLeft = false;   //< true for outflow: du/dx=0, dv/dx=0
  bool velocityNeumannRight = false;  //< true for outflow: du/dx=0, dv/dx=0
  bool velocityNeumannTop = false;    //< true for free slip: du/dy=0, v=0
  bool velocityNeumannBottom = false; //< true for free slip: du/dy=0, v=0

  // Temperature BC types (false=Dirichlet, true=Neumann)
  bool temperatureNeumannBottom = false;
  bool temperatureNeumannTop = false;
  bool temperatureNeumannLeft = false;
  bool temperatureNeumannRight = false;

  /// @brief writes a string representation into the output stream
  friend std::ostream &operator<<(std::ostream &os, const Settings &s);

  // output verbosity
  bool outputAtEveryTimestep = false;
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