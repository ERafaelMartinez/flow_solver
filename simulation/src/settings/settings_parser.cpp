#include "settings.h"
#include <algorithm> // for sort
#include <fstream>   // for file operations
#include <iostream>  // for cout
#include <sstream>   // for stringstream

// TODO: Move to its own util file
const char *whitespaceCharacters = " \t\r\n\f\v";
const char commentChar = '#';
const char keyValueDelimiter = '=';

std::string trim(std::string &str) {
  // trim all whitespace characters on the left
  str.erase(0, str.find_first_not_of(whitespaceCharacters));
  // trim all whitespace character on the right
  str.erase(str.find_last_not_of(whitespaceCharacters) + 1);
  return str;
}

std::string removeCommentFromLine(std::string &line) {
  size_t comment_index = line.find(commentChar);
  if (comment_index != std::string::npos) {
    line.erase(comment_index);
  }
  return line;
}

bool isStringWhitespaceOrEmpty(std::string &str) {
  return str.find_first_not_of(whitespaceCharacters) == std::string::npos;
}

// Parse comma-separated values into a vector of integers
std::vector<int> parseIntArray(const std::string &str) {
  std::vector<int> result;
  std::stringstream ss(str);
  std::string token;

  while (std::getline(ss, token, ',')) {
    token = trim(token);
    if (!token.empty()) {
      result.push_back(std::atoi(token.c_str()));
    }
  }
  return result;
}

// Parse comma-separated values into a vector of doubles
std::vector<double> parseDoubleArray(const std::string &str) {
  std::vector<double> result;
  std::stringstream ss(str);
  std::string token;

  while (std::getline(ss, token, ',')) {
    token = trim(token);
    if (!token.empty()) {
      result.push_back(std::atof(token.c_str()));
    }
  }
  return result;
}

void SettingsParser::parseParameter(Settings &settings,
                                    std::string parameter_name,
                                    std::string value_to_parse) {
  if (parameter_name == "nCellsX") {
    settings.nCells[0] = atoi(value_to_parse.c_str());
  } else if (parameter_name == "nCellsY") {
    settings.nCells[1] = atoi(value_to_parse.c_str());
  } else if (parameter_name == "physicalSizeX") {
    settings.physicalSize[0] = atof(value_to_parse.c_str());
  } else if (parameter_name == "physicalSizeY") {
    settings.physicalSize[1] = atof(value_to_parse.c_str());
  } else if (parameter_name == "re") {
    settings.re = atof(value_to_parse.c_str());
  } else if (parameter_name == "pr") {
    settings.pr = atof(value_to_parse.c_str());
  } else if (parameter_name == "endTime") {
    settings.endTime = atof(value_to_parse.c_str());
  } else if (parameter_name == "tau") {
    settings.tau = atof(value_to_parse.c_str());
  } else if (parameter_name == "maximumDt") {
    settings.maximumDt = atof(value_to_parse.c_str());
  } else if (parameter_name == "beta") {
    settings.beta = atof(value_to_parse.c_str());
  } else if (parameter_name == "gX") {
    settings.g[0] = atof(value_to_parse.c_str());
  } else if (parameter_name == "gY") {
    settings.g[1] = atof(value_to_parse.c_str());
  } else if (parameter_name == "useDonorCell") {
    // TODO: Check if this is robust
    // ane maybe use isstreamstring with boolalpha
    settings.useDonorCell = value_to_parse == "true";
  } else if (parameter_name == "alpha") {
    settings.alpha = atof(value_to_parse.c_str());
  }

  else if (parameter_name == "dirichletBottomX") {
    settings.dirichletBcBottom[0] = atof(value_to_parse.c_str());
  } else if (parameter_name == "dirichletBottomY") {
    settings.dirichletBcBottom[1] = atof(value_to_parse.c_str());
  }

  else if (parameter_name == "dirichletTopX") {
    settings.dirichletBcTop[0] = atof(value_to_parse.c_str());
  } else if (parameter_name == "dirichletTopY") {
    settings.dirichletBcTop[1] = atof(value_to_parse.c_str());
  }

  else if (parameter_name == "dirichletLeftX") {
    settings.dirichletBcLeft[0] = atof(value_to_parse.c_str());
  } else if (parameter_name == "dirichletLeftY") {
    settings.dirichletBcLeft[1] = atof(value_to_parse.c_str());
  }

  else if (parameter_name == "dirichletRightX") {
    settings.dirichletBcRight[0] = atof(value_to_parse.c_str());
  } else if (parameter_name == "dirichletRightY") {
    settings.dirichletBcRight[1] = atof(value_to_parse.c_str());
  } else if (parameter_name == "dirichletBottomT") {
    settings.temperatureBcBottom = atof(value_to_parse.c_str());
  } else if (parameter_name == "dirichletTopT") {
    settings.temperatureBcTop = atof(value_to_parse.c_str());
  } else if (parameter_name == "dirichletLeftT") {
    settings.temperatureBcLeft = atof(value_to_parse.c_str());
  } else if (parameter_name == "dirichletRightT") {
    settings.temperatureBcRight = atof(value_to_parse.c_str());
  }

  else if (parameter_name == "pressureSolver") {
    // TODO: Use enum insteam
    settings.pressureSolver = value_to_parse;
  } else if (parameter_name == "omega") {
    settings.omega = atof(value_to_parse.c_str());
  } else if (parameter_name == "epsilon") {
    settings.epsilon = atof(value_to_parse.c_str());
  } else if (parameter_name == "maximumNumberOfIterations") {
    settings.maximumNumberOfIterations = atof(value_to_parse.c_str());
  } else if (parameter_name == "simulationName") {
    settings.simulationName = value_to_parse;
  }
  // Obstacle configuration
  else if (parameter_name == "obstacleAttachment") {
    settings.obstacleAttachment = parseIntArray(value_to_parse);
  } else if (parameter_name == "obstaclePositionX") {
    settings.obstaclePositionX = parseDoubleArray(value_to_parse);
  } else if (parameter_name == "obstacleThicknessCells") {
    settings.obstacleThicknessCells = std::atoi(value_to_parse.c_str());
  } else if (parameter_name == "obstacleLength") {
    settings.obstacleLength = std::atof(value_to_parse.c_str());
  } else if (parameter_name == "heatSourceHeight") {
    settings.heatSourceHeight = parseDoubleArray(value_to_parse);
  } else if (parameter_name == "heatSourceThickness") {
    settings.heatSourceThickness = parseIntArray(value_to_parse);
  } else if (parameter_name == "heatSourceTemperature") {
    settings.heatSourceTemperature = parseDoubleArray(value_to_parse);
  } else if (parameter_name == "initialTemperature") {
    settings.initialTemperature = std::atof(value_to_parse.c_str());
  } else if (parameter_name == "obstacleTemperature") {
    settings.obstacleTemperature = std::atof(value_to_parse.c_str());
  } else if (parameter_name == "velocityNeumannLeft") {
    settings.velocityNeumannLeft = value_to_parse == "true";
  } else if (parameter_name == "velocityNeumannRight") {
    settings.velocityNeumannRight = value_to_parse == "true";
  } else if (parameter_name == "velocityNeumannTop") {
    settings.velocityNeumannTop = value_to_parse == "true";
  } else if (parameter_name == "velocityNeumannBottom") {
    settings.velocityNeumannBottom = value_to_parse == "true";
  } else if (parameter_name == "temperatureNeumannBottom") {
    settings.temperatureNeumannBottom = value_to_parse == "true";
  } else if (parameter_name == "temperatureNeumannTop") {
    settings.temperatureNeumannTop = value_to_parse == "true";
  } else if (parameter_name == "temperatureNeumannLeft") {
    settings.temperatureNeumannLeft = value_to_parse == "true";
  } else if (parameter_name == "temperatureNeumannRight") {
    settings.temperatureNeumannRight = value_to_parse == "true";
  } else if (parameter_name == "outputAtEveryTimestep") {
    settings.outputAtEveryTimestep = value_to_parse == "true";
  }
}
Settings SettingsParser::loadFromFile(std::string filename) {
  // open the file
  std::ifstream file(filename.c_str(), std::ios::in);

  Settings settings;

  // check if file is open
  if (!file.is_open()) {
    std::cerr << "Error: Could not open parameter file \"" << filename << "\"."
              << std::endl;
    // TODO: Do we want to return a bool or throw an exception here so that the
    // app aborts?
    throw std::invalid_argument("file could not be opened!");
  }

  // loop over each line in the file
  for (int lineNo = 0; !file.eof(); lineNo++) {
    std::string line;
    std::getline(file, line);

#ifndef NDEBUG
    std::cout << "Parsing line " << lineNo << ": " << line << std::endl;
#endif

    line = removeCommentFromLine(line);
    line = trim(line);
    if (line.empty()) {
#ifndef NDEBUG
      std::cout << "\t empty line or comment, skipping line" << std::endl;
#endif
      continue;
    }

    // split name and value
    size_t delimiter_index = line.find(keyValueDelimiter);
    if (delimiter_index == std::string::npos) {
#ifndef NDEBUG
      std::cout << "\t no equal sign found, skipping line" << std::endl;
#endif
      continue;
    }

    std::string parameter_name = line.substr(0, delimiter_index);
    parameter_name = trim(parameter_name);

    std::string value_to_parse = line.substr(delimiter_index + 1);
    value_to_parse = trim(value_to_parse);

    if (isStringWhitespaceOrEmpty(parameter_name) ||
        isStringWhitespaceOrEmpty(value_to_parse)) {
#ifndef NDEBUG
      std::cout << "\t parameter name or value are empty, skipping line"
                << std::endl;
#endif
      continue;
    }

#ifndef NDEBUG
    std::cout << "\t parsing parameter: " << parameter_name
              << ", with value: " << value_to_parse << std::endl;
#endif
    parseParameter(settings, parameter_name, value_to_parse);
  }

  // Sanity checks for obstacle configuration
  if (!settings.obstacleAttachment.empty() ||
      !settings.obstaclePositionX.empty()) {
    // Check 1: Array lengths must match
    if (settings.obstacleAttachment.size() !=
        settings.obstaclePositionX.size()) {
      std::cerr << "Error: obstacleAttachment and obstaclePositionX arrays "
                   "must have the same length!"
                << std::endl;
      std::cerr << "  obstacleAttachment has "
                << settings.obstacleAttachment.size() << " elements"
                << std::endl;
      std::cerr << "  obstaclePositionX has "
                << settings.obstaclePositionX.size() << " elements"
                << std::endl;
      throw std::invalid_argument("Obstacle array length mismatch");
    }

    // Check 2: All attachment values must be 0 or 1
    for (size_t i = 0; i < settings.obstacleAttachment.size(); ++i) {
      if (settings.obstacleAttachment[i] != 0 &&
          settings.obstacleAttachment[i] != 1) {
        std::cerr << "Error: obstacleAttachment[" << i
                  << "] = " << settings.obstacleAttachment[i]
                  << " is invalid. Must be 0 (bottom) or 1 (top)." << std::endl;
        throw std::invalid_argument("Invalid obstacle attachment value");
      }
    }

    // Check 3: All positions must be within domain bounds
    for (size_t i = 0; i < settings.obstaclePositionX.size(); ++i) {
      if (settings.obstaclePositionX[i] < 0 ||
          settings.obstaclePositionX[i] > settings.physicalSize[0]) {
        std::cerr << "Error: obstaclePositionX[" << i
                  << "] = " << settings.obstaclePositionX[i]
                  << " is outside domain bounds [0, "
                  << settings.physicalSize[0] << "]" << std::endl;
        throw std::invalid_argument("Obstacle position outside domain");
      }
    }

    // Check 4: Total obstacle width must be less than domain width
    // For vertical obstacles: thickness (in cells) determines horizontal extent
    double cellWidth = settings.physicalSize[0] / settings.nCells[0];
    double obstacleWidth = settings.obstacleThicknessCells * cellWidth;
    double totalObstacleWidth =
        settings.obstacleAttachment.size() * obstacleWidth;
    if (totalObstacleWidth >= settings.physicalSize[0]) {
      std::cerr << "Error: Total obstacle width (" << totalObstacleWidth
                << ") must be less than domain width ("
                << settings.physicalSize[0] << ")" << std::endl;
      throw std::invalid_argument("Obstacles too wide for domain");
    }

    // Check 5: Minimum separation between obstacles (2 cells)
    if (settings.obstaclePositionX.size() > 1) {
      double cellWidth = settings.physicalSize[0] / settings.nCells[0];
      double obstacleWidth = settings.obstacleThicknessCells * cellWidth;
      double minSeparation = 2.0 * cellWidth; // At least 2 cells
      double requiredGap = obstacleWidth + minSeparation;

      // Create sorted copy of positions for checking adjacency
      std::vector<double> sortedPositions = settings.obstaclePositionX;
      std::sort(sortedPositions.begin(), sortedPositions.end());

      for (size_t i = 0; i < sortedPositions.size() - 1; ++i) {
        double gap = sortedPositions[i + 1] - sortedPositions[i];

        if (gap < requiredGap) {
          std::cerr << "Error: Obstacles at x=" << sortedPositions[i]
                    << " and x=" << sortedPositions[i + 1]
                    << " are too close (gap=" << gap
                    << ", required >= " << requiredGap << ")" << std::endl;
          throw std::invalid_argument(
              "Obstacles must be separated by at least 2 cells");
        }
      }
    }
  }

  // Sanity checks for Heat Sources
  if (!settings.heatSourceHeight.empty()) {
    size_t n = settings.heatSourceHeight.size();
    if (settings.heatSourceThickness.size() != n ||
        settings.heatSourceTemperature.size() != n) {
      std::cerr << "Error: heatSource arrays (Height, Thickness, Temperature) "
                   "must have same length!"
                << std::endl;
      throw std::invalid_argument("Heat source array mismatch");
    }
    for (double h : settings.heatSourceHeight) {
      if (h < 0.0 || h > 1.0) {
        throw std::invalid_argument(
            "Heat source height must be relative (0.0 to 1.0)");
      }
    }
  }

#ifndef NDEBUG
  std::cout << "Obstacle configuration validated successfully:" << std::endl;
  std::cout << "  Number of obstacles: " << settings.obstacleAttachment.size()
            << std::endl;
  for (size_t i = 0; i < settings.obstacleAttachment.size(); ++i) {
    std::cout << "    Obstacle " << i << ": "
              << (settings.obstacleAttachment[i] == 1 ? "top" : "bottom")
              << " wall, x = " << settings.obstaclePositionX[i] << std::endl;
  }
#endif

  std::cout << "Finished parsing!" << std::endl;
  std::cout << settings << std::endl;

  return settings;
}
