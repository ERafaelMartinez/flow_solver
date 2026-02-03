#include "staggered_grid.h"
#include "../settings/settings.h"

StaggeredGrid::StaggeredGrid(std::array<int, 2> gridSize,
                             std::array<double, 2> cellSize)
    : _gridSize(gridSize), _cellSize(cellSize),
      _u(getVarGridSize(gridSize, _uBoundaries), {0.0, -0.5}, cellSize),
      _f(getVarGridSize(gridSize, _fBoundaries), {0.0, -0.5}, cellSize),

      _v(getVarGridSize(gridSize, _vBoundaries), {-0.5, 0.0}, cellSize),
      _g(getVarGridSize(gridSize, _gBoundaries), {-0.5, 0.0}, cellSize),

      _p(getVarGridSize(gridSize, _pBoundaries), {-0.5, -0.5}, cellSize),
      _rhs(getVarGridSize(gridSize, _rhsBoundaries), {-0.5, -0.5}, cellSize),
      _T(getVarGridSize(gridSize, _TBoundaries), {-0.5, -0.5}, cellSize),

      // Initialize cellType with same layout as pressure (cell-centered)
      _cellType(getVarGridSize(gridSize, _pBoundaries), {-0.5, -0.5},
                cellSize) {
  // All cells start as FLUID (value 0.0), obstacles are marked later
  _cellType.setToZero();
}

void StaggeredGrid::initializeObstacles(const Settings *settings) {
  if (settings == nullptr) {
    return;
  }

  // No obstacles if arrays are empty
  if (settings->obstacleAttachment.empty() ||
      settings->obstaclePositionX.empty()) {
    return;
  }

  const int nObstacles = settings->obstacleAttachment.size();
  const double dx = _cellSize[0];
  const double dy = _cellSize[1];

  // Calculate obstacle dimensions in cells
  // For vertical obstacles: length = vertical extent, thickness = horizontal
  // width
  const int obstacleLengthCells = static_cast<int>(
      settings->obstacleLength * _gridSize[1]); // Fraction of HEIGHT
  const int obstacleThicknessCells =
      settings->obstacleThicknessCells; // Horizontal width in cells

  for (int k = 0; k < nObstacles; ++k) {
    const int attachment = settings->obstacleAttachment[k]; // 0=bottom, 1=top
    const double posX = settings->obstaclePositionX[k];

    // Convert physical x-position to cell index (centered)
    const int centerI = static_cast<int>(posX / dx) + pIBegin();

    // Calculate obstacle bounds in i-direction (x) - this is the THICKNESS
    const int iStart = centerI - obstacleThicknessCells / 2;
    const int iEnd = iStart + obstacleThicknessCells - 1;

    // Calculate obstacle bounds in j-direction (y) - this is the LENGTH
    // (vertical extent)
    int jStart, jEnd;
    if (attachment == 1) { // Top wall
      // Obstacle extends downward from top
      jEnd = pJEnd();
      jStart = jEnd - obstacleLengthCells + 1;
    } else { // Bottom wall (attachment == 0)
      // Obstacle extends upward from bottom
      jStart = pJBegin();
      jEnd = jStart + obstacleLengthCells - 1;
    }

    // Mark all cells within obstacle bounds as OBSTACLE
    for (int i = iStart; i <= iEnd; ++i) {
      for (int j = jStart; j <= jEnd; ++j) {
        if (i >= pIBegin() && i <= pIEnd() && j >= pJBegin() && j <= pJEnd()) {
          _cellType.at(i, j) = CELL_OBSTACLE;
        }
      }
    }
  }
}

void StaggeredGrid::initializeHeatSources(const Settings *settings) {
  if (settings == nullptr) {
    return;
  }
  if (settings->heatSourceHeight.empty()) {
    return;
  }

  const int nSources = settings->heatSourceHeight.size();
  const double dy = _cellSize[1];
  const double phyH = settings->physicalSize[1];

  for (int k = 0; k < nSources; ++k) {
    double relY = settings->heatSourceHeight[k];
    double posY = relY * phyH;
    int thick = settings->heatSourceThickness[k];
    double temp = settings->heatSourceTemperature[k];

    // Convert physical y-position to cell index (centered)
    int centerJ = static_cast<int>(posY / dy) + pJBegin();

    // Calculate bounds
    int jStart = centerJ - thick / 2;
    int jEnd = jStart + thick - 1;

    // Clip to domain
    if (jStart < pJBegin())
      jStart = pJBegin();
    if (jEnd > pJEnd())
      jEnd = pJEnd();

    if (jStart <= jEnd) {
      HeatSourceData hs;
      hs.jStart = jStart;
      hs.jEnd = jEnd;
      hs.temperature = temp;
      _heatSources.push_back(hs);
#ifndef NDEBUG
      std::cout << "Initialized Heat Source " << k << ": Y=" << relY << " ("
                << posY << "), Cells=" << thick << ", J=" << jStart << "-"
                << jEnd << ", T=" << temp << std::endl;
#endif
    }
  }
}