#pragma once

#include "CurrentBoundaries.h"

#include "MPI_Topology.h"
#include "MPI_FieldExchanger.h"

namespace pfc
{

class MPI_PeriodicalCurrentBoundaryConditionFdtd : public CurrentBoundaryCondition<YeeGrid>
{
protected:
    std::shared_ptr<mpi::FieldExchanger> exchanger;
    std::shared_ptr<mpi::Topology> topology;
    int rank;

    void checkCommunicator()
    {
        if (!topology->isValidOnThisRank())
            throw std::runtime_error("Attempted to create MPI_FieldBoundaryCondition on rank, that does not participate in topology!");
    }

public:

    MPI_PeriodicalCurrentBoundaryConditionFdtd(YeeGrid* grid, 
            std::shared_ptr<mpi::FieldExchanger> field_exchanger,
            std::shared_ptr<mpi::Topology> mpi_topology, int mpi_rank) :
        CurrentBoundaryCondition(grid), exchanger(field_exchanger), topology(mpi_topology), rank(mpi_rank)
    {
        checkCommunicator();
    }

    void updateCurrentBoundaries() override { 
        exchanger->performExchangeSequence(this->grid->Jx.getData(), topology, rank, topology->getTopologyCommunicator(), 0);
        exchanger->performExchangeSequence(this->grid->Jy.getData(), topology, rank, topology->getTopologyCommunicator(), 1);
        exchanger->performExchangeSequence(this->grid->Jz.getData(), topology, rank, topology->getTopologyCommunicator(), 2);
        MPI_Barrier(topology->getTopologyCommunicator());
    }
};

} // namespace pfc