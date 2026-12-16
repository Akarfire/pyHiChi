#pragma once

#include "ParticleBoundaries.h"

#include "MPI_ParticleTransfer.h"
#include "MPI_ParticleExchanger.h"

namespace pfc
{

template<class TParticleTransfer>
class MPI_PeriodicalParticleBoundaryConditions : ParticleBoundaryConditions 
{
protected:
    mpi::ParticleExchanger<typename TParticleTransfer::ParticleData> particleExchanger;
    typename TParticleTransfer::ParticleData sendParticleData[27];
    typename TParticleTransfer::ParticleData recvParticleDatadata[27];

    int expectedSendParticles[27] = {};

    int rank;
    std::shared_ptr<mpi::Topology> topology;

public:
    MPI_PeriodicalParticleBoundaryConditions(std::shared_ptr<mpi::Topology> mpi_topology, int mpi_rank) 
        : topology(mpi_topology), rank(mpi_rank) {}

    template <class T_ParticleArray, GridTypes gridType>
    void updateParticlePosition(Grid<FP, gridType> * grid, T_ParticleArray* particleArray)
    {
        pfc::FP3 lower_bound = grid->origin + grid->steps * grid->getNumExternalLeftCells();
        pfc::FP3 upper_bound = lower_bound + grid->numInternalCells * grid->steps;

        TParticleTransfer::StorageInterface::collectParticles(particleArray, sendParticleData, lower_bound, upper_bound, rank, topology, expectedSendParticles);
        particleExchanger.exchangeParticles(sendParticleData, recvParticleDatadata, rank, topology);
        TParticleTransfer::StorageInterface::insertParticles(particleArray, recvParticleDatadata, lower_bound, upper_bound, rank, topology);
    }
};

} // namespace pfc