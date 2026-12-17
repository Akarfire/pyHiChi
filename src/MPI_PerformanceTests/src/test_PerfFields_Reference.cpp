#include <iostream>
#include <chrono>
#include <memory>

#include "MpiPerfTestUtilities.h"
#include "Fdtd.h"

#ifdef __USE_OMP__
    #include <omp.h>
#endif

//#define VERIFY

using namespace pfc;

class ReferencePerfTest
{
    // CONFIGURATION

    using FieldSolverType = FDTD;
    using GridType = YeeGrid;

    const int dimension = 3;
    const CoordinateEnum axis = CoordinateEnum::x;

    std::unique_ptr<FieldSolverType> fieldSolver;
    std::unique_ptr<GridType> grid;
    Int3 gridSize;
    FP3 gridStep;
    FP3 mainMinCoords = FP3(0, 0, 0);
    FP3 mainMaxCoords = FP3(0, 0, 0);
    FP timeStep = 0;
    FP3 minCoords, maxCoords;
    int numSteps = 0;

    const FP maxError = 1e-2;

    // HELPERS

    void initializeGrid() {
        Int3 begin = Int3(0, 0, 0);
        Int3 end = grid->numCells;

        for (int i = begin.x; i < end.x; i++)
            for (int j = begin.y; j < end.y; j++)
                for (int k = begin.z; k < end.z; k++) {
                    FP3 coords = grid->ExPosition(i, j, k);
                    grid->Ex(i, j, k) = eFunc(coords.x, coords.y, coords.z, 0).x;
                    coords = grid->EyPosition(i, j, k);
                    grid->Ey(i, j, k) = eFunc(coords.x, coords.y, coords.z, 0).y;
                    coords = grid->EzPosition(i, j, k);
                    grid->Ez(i, j, k) = eFunc(coords.x, coords.y, coords.z, 0).z;
                    coords = grid->BxPosition(i, j, k);
                    grid->Bx(i, j, k) = bFunc(coords.x, coords.y, coords.z, 0).x;
                    coords = grid->ByPosition(i, j, k);
                    grid->By(i, j, k) = bFunc(coords.x, coords.y, coords.z, 0).y;
                    coords = grid->BzPosition(i, j, k);
                    grid->Bz(i, j, k) = bFunc(coords.x, coords.y, coords.z, 0).z;
                }
    }

    FP fieldFunc(FP x, FP y, FP z, FP t) {
        FP3 coord(x, y, z);
        int axis0 = (int)axis;
        return sin((FP)2.0 * constants::pi / (mainMaxCoords[axis0] - mainMinCoords[axis0]) *
            (coord[axis0] - constants::c * t - mainMinCoords[axis0]));
    }

    FP3 eFunc(FP x, FP y, FP z, FP t) {
        CoordinateEnum axisE = CoordinateEnum(((int)axis + 1) % 3);
        FP3 e;
        e[(int)axisE] = fieldFunc(x, y, z, t);
        return e;
    }

    FP3 bFunc(FP x, FP y, FP z, FP t) {
        CoordinateEnum axisB = CoordinateEnum(((int)axis + 2) % 3);
        FP3 b;
        b[(int)axisB] = fieldFunc(x, y, z, t);
        return b;
    }

public:
    // Constructor / Runner
    ReferencePerfTest(const int gridSizeLongitudinal, const int gridSizeTransverse, std::ofstream& logStream)
    {
        auto total_start = std::chrono::high_resolution_clock::now();

        // Setup 
        
        auto setup_start = std::chrono::high_resolution_clock::now();

        Int3 mainGridSize = Int3(1, 1, 1);
        for (int d = 0; d < dimension; d++) 
        {
            mainGridSize[d] = gridSizeTransverse;
        }
        mainGridSize[(int)axis] = gridSizeLongitudinal;

        mainMinCoords = FP3(0, 0, 0);
        mainMaxCoords = constants::c * (FP3)mainGridSize;
        gridStep = (mainMaxCoords - mainMinCoords) / (FP3)mainGridSize;

        minCoords = mainMinCoords;
        gridSize = mainGridSize;

        grid.reset(new GridType(gridSize, minCoords, gridStep, gridSize));

        timeStep = 0.5 * FieldSolverType::getCourantConditionTimeStep(gridStep);
        numSteps = (int)((mainMaxCoords - mainMinCoords)[(int)axis] /
            (constants::c * timeStep) * 0.2);

        fieldSolver.reset(new FieldSolverType(grid.get(), timeStep));
        fieldSolver->setPeriodicalBoundaryConditions();
        
        auto setup_end = std::chrono::high_resolution_clock::now();
        auto setup_duration = std::chrono::duration<double, std::milli>(setup_end - setup_start);
        logStream << " Setup Time: " << setup_duration.count() << " ms" << std::endl;

        // Grid initialization
        auto grid_start = std::chrono::high_resolution_clock::now();

        initializeGrid();

        auto grid_end = std::chrono::high_resolution_clock::now();
        auto grid_duration = std::chrono::duration<double, std::milli>(grid_end - grid_start);
        logStream << " Grid Initialization Time: " << grid_duration.count() << " ms" << std::endl;

        logStream << " True Grid Size: " << grid->numCells << std::endl;

        // Running
        auto run_start = std::chrono::high_resolution_clock::now();

        for (int step = 0; step < this->numSteps; ++step)
        {
            this->fieldSolver->updateFields();
        }

        auto run_end = std::chrono::high_resolution_clock::now();
        auto run_duration = std::chrono::duration<double, std::milli>(run_end - run_start);
        logStream << " Run Time: " << run_duration.count() << " ms" << std::endl;

        // Verification
        #ifdef VERIFY
            FP finalT = this->fieldSolver->dt * this->numSteps;

            Int3 begin = this->fieldSolver->internalIndexBegin;
            Int3 end = this->fieldSolver->internalIndexEnd;

            bool verified = true;

            for (int i = begin.x; i < end.x; ++i)
                for (int j = begin.y; j < end.y; ++j)
                    for (int k = begin.z; k < end.z; ++k)
                    {
                        FP3 expectedE, actualE;
                        FP3 coords = this->grid->ExPosition(i, j, k);
                        expectedE.x = this->eFunc(coords.x, coords.y, coords.z, finalT).x;
                        coords = this->grid->EyPosition(i, j, k);
                        expectedE.y = this->eFunc(coords.x, coords.y, coords.z, finalT).y;
                        coords = this->grid->EzPosition(i, j, k);
                        expectedE.z = this->eFunc(coords.x, coords.y, coords.z, finalT).z;
                        actualE.x = this->grid->Ex(i, j, k);
                        actualE.y = this->grid->Ey(i, j, k);
                        actualE.z = this->grid->Ez(i, j, k);
                            
                        if (abs(expectedE.norm() - actualE.norm()) > this->maxError)
                        {
                            verified = false;
                            break;
                        }
                    }

            for (int i = begin.x; i < end.x; ++i)
                for (int j = begin.y; j < end.y; ++j)
                    for (int k = begin.z; k < end.z; ++k)
                    {
                        FP3 expectedB, actualB;
                        FP3 coords = this->grid->BxPosition(i, j, k);
                        expectedB.x = this->bFunc(coords.x, coords.y, coords.z, finalT).x;
                        coords = this->grid->ByPosition(i, j, k);
                        expectedB.y = this->bFunc(coords.x, coords.y, coords.z, finalT).y;
                        coords = this->grid->BzPosition(i, j, k);
                        expectedB.z = this->bFunc(coords.x, coords.y, coords.z, finalT).z;
                        actualB.x = this->grid->Bx(i, j, k);
                        actualB.y = this->grid->By(i, j, k);
                        actualB.z = this->grid->Bz(i, j, k);

                        if (abs(expectedB.norm() - actualB.norm()) > this->maxError)
                        {
                            verified = false;
                            break;
                        }
                    }

            logStream << " Verification Result: " << verified << std::endl;
        #endif

        auto total_end = std::chrono::high_resolution_clock::now();
        auto total_duration = std::chrono::duration<double, std::milli>(total_end - total_start);
        
        logStream << "Total Time: " << total_duration.count() << " ms" << std::endl;
    }
};


int main(int argc, char** argv)
{
    ProgramOptions opts;
    if (!ProgramOptions::parse(argc, argv, opts))
    {
        ProgramOptions::printUsage(argv[0]);
        return 1;
    }

    pfc::Int3 sections(1, 1, 1);
    std::ofstream logStream = openPerfLog(opts, sections, 0, true);

    #ifdef __USE_OMP__
        const char* env = getenv("OMP_NUM_THREADS");
        logStream << "=== OpenMP environment ===\n"
                << "  OMP_NUM_THREADS (env)   = " << (env ? env : "(unset)") << "\n"
                << "  omp_get_max_threads()   = " << omp_get_max_threads() << "\n"
                << "  omp_get_num_procs()     = " << omp_get_num_procs() << "\n"
                << "  omp_get_dynamic()       = " << omp_get_dynamic() << "\n"
                << "  omp_get_max_active_levels()        = " << omp_get_max_active_levels() << "\n"
                << "==========================\n";
    #endif

    logStream << "grid-longitudinal = " << opts.gridSizeLongitudinal << "\n"
        << "grid-transverse   = " << opts.gridSizeTransverse   << "\n"
        << "sections          = (1, 1, 1)\n";

    ReferencePerfTest baseline(opts.gridSizeLongitudinal,
                               opts.gridSizeTransverse,
                               logStream);

    return 0;
}