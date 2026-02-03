#pragma once

#include "../storage/field_variable.h"
#include <array>
#include <stdexcept>

// Forward declaration
struct Settings;

class StaggeredGrid {
public:
  // Cell type for marking fluid vs obstacle cells
  enum CellType { CELL_FLUID = 0, CELL_OBSTACLE = 1 };

  // Heat source definition (indices)
  struct HeatSourceData {
    int jStart;
    int jEnd;
    double temperature;
  };

private:
  enum INDEX_TYPE { I_BEGIN, I_END, J_BEGIN, J_END };

  // {top, right, bottom, left}
  std::array<int, 4> _uBoundaries = {1, 1, 1, 1};
  std::array<int, 4> _vBoundaries = {1, 1, 1, 1};
  std::array<int, 4> _pBoundaries = {1, 1, 1, 1};
  std::array<int, 4> _TBoundaries = {1, 1, 1, 1};
  std::array<int, 4> _rhsBoundaries = {1, 1, 1, 1};
  std::array<int, 4> _fBoundaries = {1, 1, 1, 1};
  std::array<int, 4> _gBoundaries = {1, 1, 1, 1};

  std::array<int, 2> _gridSize;
  std::array<double, 2> _cellSize;

  FieldVariable _u;
  FieldVariable _v;
  FieldVariable _p;
  FieldVariable _T;
  FieldVariable _rhs;
  FieldVariable _g;
  FieldVariable _f;

  // Cell type field: marks each cell as FLUID or OBSTACLE
  FieldVariable _cellType;

  // Heat sources
  std::vector<HeatSourceData> _heatSources;

  std::array<int, 2> getVarGridSize(std::array<int, 2> gridSize,
                                    std::array<int, 4> boundaries) const {
    std::array<int, 2> varGridSize;
    varGridSize[0] = gridSize[0] + boundaries[1] + boundaries[3];
    varGridSize[1] = gridSize[1] + boundaries[0] + boundaries[2];
    return varGridSize;
  }

  int getInnerIndex(FieldVariable var, std::array<int, 4> boundaries,
                    INDEX_TYPE index_type) const {
    switch (index_type) {
    case I_BEGIN: {
      return 0 + boundaries[3];
    }
    case I_END: {
      return var.size()[0] - boundaries[1] - 1;
    }
    case J_BEGIN: {
      return 0 + boundaries[2];
    }
    case J_END: {
      return var.size()[1] - boundaries[0] - 1;
    }
    default:
      throw std::invalid_argument("Invalid INDEX_TYPE value");
    }
  }

public:
  StaggeredGrid(std::array<int, 2> gridSize, std::array<double, 2> cellSize);

  std::array<int, 2> gridSize() const { return _gridSize; }
  std::array<double, 2> cellSize() const { return _cellSize; }

  // Alias for cellSize, used by Discretization callers expecting meshWidth
  const std::array<double, 2> &meshWidth() const { return _cellSize; }
  // Further aliases for cellSize, used by Discretization callers expecting
  // meshWidth
  const double &dx() const { return _cellSize[0]; }
  const double &dy() const { return _cellSize[1]; }

  // Alias for gridSize, used by Discretization callers expecting nCells
  const std::array<int, 2> &nCells() const { return _gridSize; }

  // Further aliases for gridSize, used by Discretization callers expecting
  // nCells
  const int &nCellsX() const { return _gridSize[0]; }
  const int &nCellsY() const { return _gridSize[1]; }

  FieldVariable &u() { return _u; }
  const FieldVariable &u() const { return _u; }

  FieldVariable &v() { return _v; }
  const FieldVariable &v() const { return _v; }

  FieldVariable &p() { return _p; }
  const FieldVariable &p() const { return _p; }

  FieldVariable &T() { return _T; }
  const FieldVariable &T() const { return _T; }

  FieldVariable &rhs() { return _rhs; }
  const FieldVariable &rhs() const { return _rhs; }

  FieldVariable &g() { return _g; }
  const FieldVariable &g() const { return _g; }

  FieldVariable &f() { return _f; }
  const FieldVariable &f() const { return _f; }

  // Cell type accessors
  const FieldVariable &cellType() const { return _cellType; }

  // Fast O(1) check if a cell is fluid (not obstacle)
  bool isFluidCell(int i, int j) const {
    return static_cast<int>(_cellType.at(i, j)) == CELL_FLUID;
  }

  // Fast O(1) check if a cell is obstacle
  bool isObstacleCell(int i, int j) const {
    return static_cast<int>(_cellType.at(i, j)) == CELL_OBSTACLE;
  }

  // Initialize obstacles from settings
  void initializeObstacles(const Settings *settings);
  void initializeHeatSources(const Settings *settings);

  const std::vector<HeatSourceData> &heatSources() const {
    return _heatSources;
  }

  int uIBegin() const { return getInnerIndex(_u, _uBoundaries, I_BEGIN); }
  int uIEnd() const { return getInnerIndex(_u, _uBoundaries, I_END); }
  int uJBegin() const { return getInnerIndex(_u, _uBoundaries, J_BEGIN); }
  int uJEnd() const { return getInnerIndex(_u, _uBoundaries, J_END); }

  int vIBegin() const { return getInnerIndex(_v, _vBoundaries, I_BEGIN); }
  int vIEnd() const { return getInnerIndex(_v, _vBoundaries, I_END); }
  int vJBegin() const { return getInnerIndex(_v, _vBoundaries, J_BEGIN); }
  int vJEnd() const { return getInnerIndex(_v, _vBoundaries, J_END); }

  int pIBegin() const { return getInnerIndex(_p, _pBoundaries, I_BEGIN); }
  int pIEnd() const { return getInnerIndex(_p, _pBoundaries, I_END); }
  int pJBegin() const { return getInnerIndex(_p, _pBoundaries, J_BEGIN); }
  int pJEnd() const { return getInnerIndex(_p, _pBoundaries, J_END); }

  int TIBegin() const { return getInnerIndex(_T, _TBoundaries, I_BEGIN); }
  int TIEnd() const { return getInnerIndex(_T, _TBoundaries, I_END); }
  int TJBegin() const { return getInnerIndex(_T, _TBoundaries, J_BEGIN); }
  int TJEnd() const { return getInnerIndex(_T, _TBoundaries, J_END); }

  int rhsIBegin() const { return getInnerIndex(_rhs, _rhsBoundaries, I_BEGIN); }
  int rhsIEnd() const { return getInnerIndex(_rhs, _rhsBoundaries, I_END); }
  int rhsJBegin() const { return getInnerIndex(_rhs, _rhsBoundaries, J_BEGIN); }
  int rhsJEnd() const { return getInnerIndex(_rhs, _rhsBoundaries, J_END); }

  int gIBegin() const { return getInnerIndex(_g, _gBoundaries, I_BEGIN); }
  int gIEnd() const { return getInnerIndex(_g, _gBoundaries, I_END); }
  int gJBegin() const { return getInnerIndex(_g, _gBoundaries, J_BEGIN); }
  int gJEnd() const { return getInnerIndex(_g, _gBoundaries, J_END); }

  int fIBegin() const { return getInnerIndex(_f, _fBoundaries, I_BEGIN); }
  int fIEnd() const { return getInnerIndex(_f, _fBoundaries, I_END); }
  int fJBegin() const { return getInnerIndex(_f, _fBoundaries, J_BEGIN); }
  int fJEnd() const { return getInnerIndex(_f, _fBoundaries, J_END); }
};
