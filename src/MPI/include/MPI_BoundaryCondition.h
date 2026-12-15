#pragma once

#include "FieldBoundaryCondition.h"
#include "MPI_FieldExchanger.h"
#include "MPI_Topology.h"

#include <memory>

namespace pfc
{
    template <class GridType>
    class MPI_FieldBoundaryCondition : public FieldBoundaryCondition<GridType>
    {
    protected:
        SideEnum direction_;
        std::shared_ptr<mpi::FieldExchanger> exchanger;
        std::shared_ptr<mpi::Topology> topology;
        int rank;

        mpi::Direction mpiDirection;

    void checkCommunicator()
    {
        if (!topology->isValidOnThisRank())
            throw std::runtime_error("Attempted to create MPI_FieldBoundaryCondition on rank, that does not participate in topology!");
    }

    public:

        MPI_FieldBoundaryCondition(GridType* grid,
            Int3 leftBorderIndex, Int3 rightBorderIndex, CoordinateEnum axis, SideEnum direction,
            std::shared_ptr<mpi::FieldExchanger> fieldExchanger,
            std::shared_ptr<mpi::Topology> topology, int mpi_rank) :

            FieldBoundaryCondition<GridType>(grid, leftBorderIndex, rightBorderIndex, axis), direction_(direction),
            exchanger(fieldExchanger), topology(topology), rank(mpi_rank)
        { 
            mpiDirection = static_cast<mpi::Direction>((direction_ == SideEnum::RIGHT) ? static_cast<int>(axis) * 2 : static_cast<int>(axis) * 2 + 1);
            checkCommunicator(); 
        }

        // constructor for loading
        explicit MPI_FieldBoundaryCondition(GridType* grid,
            Int3 leftBorderIndex, Int3 rightBorderIndex, 
            std::shared_ptr<mpi::FieldExchanger> fieldExchanger,
            std::shared_ptr<mpi::Topology> topology, int mpi_rank) :

            FieldBoundaryCondition<GridType>(grid, leftBorderIndex, rightBorderIndex), 
            exchanger(fieldExchanger), topology(topology), rank(mpi_rank)
        {
            checkCommunicator();
        }

        void generateB(FP time) override;
        void generateE(FP time) override;

        virtual void save(std::ostream& ostr) override;
        virtual void load(std::istream& istr) override;

        FieldBoundaryCondition<GridType>* createInstance(
            GridType* grid, Int3 leftBorderIndex, Int3 rightBorderIndex, CoordinateEnum axis) override {
            return new MPI_FieldBoundaryCondition(grid, leftBorderIndex, rightBorderIndex, axis, direction_, exchanger, topology, rank);
        }
    };

    template <class GridType>
    inline void MPI_FieldBoundaryCondition<GridType>::generateE(FP time)
    {
        exchanger->performExchangeInDirection(this->grid->Ex.getData(), mpiDirection, topology, rank, topology->getTopologyCommunicator(), 0);
        exchanger->performExchangeInDirection(this->grid->Ey.getData(), mpiDirection, topology, rank, topology->getTopologyCommunicator(), 1);
        exchanger->performExchangeInDirection(this->grid->Ez.getData(), mpiDirection, topology, rank, topology->getTopologyCommunicator(), 2);
        MPI_Barrier(topology->getTopologyCommunicator());
    }

    template <class GridType>
    inline void MPI_FieldBoundaryCondition<GridType>::generateB(FP time)
    {
        exchanger->performExchangeInDirection(this->grid->Bx.getData(), mpiDirection, topology, rank, topology->getTopologyCommunicator(), 0);
        exchanger->performExchangeInDirection(this->grid->By.getData(), mpiDirection, topology, rank, topology->getTopologyCommunicator(), 1);
        exchanger->performExchangeInDirection(this->grid->Bz.getData(), mpiDirection, topology, rank, topology->getTopologyCommunicator(), 2);
        MPI_Barrier(topology->getTopologyCommunicator());
    }

    template <class GridType>
    inline void MPI_FieldBoundaryCondition<GridType>::save(std::ostream& ostr)
    {
        FieldBoundaryCondition<GridType>::save(ostr);

        ostr.write((char*)&direction_, sizeof(direction_));
    }

    template <class GridType>
    inline void MPI_FieldBoundaryCondition<GridType>::load(std::istream& istr)
    {
        FieldBoundaryCondition<GridType>::load(istr);

        istr.read((char*)&direction_, sizeof(direction_));
        mpiDirection = static_cast<mpi::Direction>((direction_ == SideEnum::RIGHT) ? static_cast<int>(this->axis) * 2 : static_cast<int>(this->axis) * 2 + 1);
    }
}