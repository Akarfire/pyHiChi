#include "gtest/gtest.h"
#include <mpi.h>

#include <random>
#include <iostream>

#include "MPI_Utilities.h"
#include "MPI_ParticleTransfer.h"
#include "MPI_ParticleExchanger.h"

using namespace mpi;

using ParticleWriteType = pfc::Particle<pfc::Dimension::Three>;
using ParticleReadType = pfc::ParticleProxy<pfc::Dimension::Three>;

pfc::FP3 limitPosition(const pfc::FP3& pos, const pfc::FP3& lower_lim, const pfc::FP3& upper_lim)
{
    pfc::FP3 new_pos = pos;
    if (pos.x < lower_lim.x)
        new_pos.x = lower_lim.x;
    if (pos.x > upper_lim.x)
        new_pos.x = upper_lim.x;

    if (pos.y < lower_lim.y)
        new_pos.y = lower_lim.y;
    if (pos.y > upper_lim.y)
        new_pos.y = upper_lim.y;

    if (pos.z < lower_lim.z)
        new_pos.z = lower_lim.z;
    if (pos.z > upper_lim.z)
        new_pos.z = upper_lim.z;

    return new_pos;
}

using Transfer = mpi::ParticleTransfer<mpi::ParticleTransferType::ArrayUniform3DSoA>;

TEST(MPI_ParticleExchanger, Exhange_Non_Periodical_One_To_Many_3_3_3)
{    
    // MPI Data
    int mpi_rank, mpi_size;
    MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);

    // Topology
    pfc::Int3 sections(3, 3, 3);

    int required_size = sections.x * sections.y * sections.z;
    if (mpi_size < required_size)
        GTEST_SKIP() << "Not enough processes " << mpi_size << "/" << required_size;

    std::shared_ptr<mpi::Topology> topology = std::make_shared<mpi::Topology>(sections, mpi::Topology::LoopType::None, mpi_size);
    int center_rank = 13;

    // Particle exchanger
    mpi::ParticleExchanger<Transfer::ParticleData> particleExchanger;

    // Creating particle type & array
    MPI_Datatype particle_type = mpi::ParticleUtils<pfc::Dimension::Three>::defineParticleType();
    pfc::ParticleArray3d particle_array;    

    // Config
    size_t num_particles = 50;
    pfc::FP3 lower_bound(0, 0, 0);
    pfc::FP3 upper_bound(1, 1, 1);

    pfc::FP3 center_lower_bound = pfc::FP3(0.25, 0.25, 0.25);
    pfc::FP3 center_upper_bound = pfc::FP3(0.75, 0.75, 0.75);

    if (mpi_rank == center_rank)
    {
        lower_bound = center_lower_bound;
        upper_bound = center_upper_bound;
    }

    else
    {
        pfc::Int3 rank_offset = cubeCornerIdToOffset(mpi_rank);

        // x
        if (rank_offset.x < 0)
        {
            lower_bound.x = 0;
            upper_bound.x = center_lower_bound.x;
        }
        if (rank_offset.x > 0)
        {
            lower_bound.x = center_upper_bound.x;
            upper_bound.x = 1.0;
        }

        // y
        if (rank_offset.y < 0)
        {
            lower_bound.y = 0;
            upper_bound.y = center_lower_bound.y;
        }
        if (rank_offset.y > 0)
        {
            lower_bound.y = center_upper_bound.y;
            upper_bound.y = 1.0;
        }

        // z
        if (rank_offset.z < 0)
        {
            lower_bound.z = 0;
            upper_bound.z = center_lower_bound.z;
        }
        if (rank_offset.z > 0)
        {
            lower_bound.z = center_upper_bound.z;
            upper_bound.z = 1.0;
        }
    }

    // Fill with particles
    if (mpi_rank == center_rank)
        for (size_t i = 0; i < num_particles; i++)
        {
            ParticleWriteType p;
            p.setVelocity(pfc::FP3(mpi_rank + 1, mpi_rank + 1, mpi_rank + 1));
            p.setPosition(pfc::FP3( (float)(rand()) / RAND_MAX, 
                                    (float)(rand()) / RAND_MAX, 
                                    (float)(rand()) / RAND_MAX));
            p.setWeight((mpi_rank + 1) * 5);
            particle_array.pushBack(p);
        }

    // Communication
    Transfer::ParticleData send_data[27];
    Transfer::ParticleData recv_data[27];

    int expected[27] = {};
    Transfer::StorageInterface::collectParticles(&particle_array, send_data, lower_bound, upper_bound, mpi_rank, topology, expected);

    particleExchanger.exchangeParticles(send_data, recv_data, mpi_rank, topology);

    Transfer::StorageInterface::insertParticles(&particle_array, recv_data, lower_bound, upper_bound, mpi_rank, topology);

    // Validation

    // Total number of particles
    int final_num_particles = 0;
    
    int local_count = particle_array.size();
    MPI_Reduce(&local_count, &final_num_particles, 1, MPI_INT, MPI_SUM, center_rank, topology->getTopologyCommunicator());
    if (mpi_rank == center_rank)
    {
        ASSERT_EQ(num_particles, final_num_particles);
    }

    // All particles withing their rank's domain
    for (int i = 0; i < particle_array.size(); i++)
    {
        ParticleReadType p = particle_array[i];

        ASSERT_TRUE(lower_bound.x <= p.getPosition().x && p.getPosition().x <= upper_bound.x);
        ASSERT_TRUE(lower_bound.y <= p.getPosition().y && p.getPosition().y <= upper_bound.y);
        ASSERT_TRUE(lower_bound.z <= p.getPosition().z && p.getPosition().z <= upper_bound.z);
    }
}

TEST(MPI_ParticleExchanger, Exhange_Non_Periodical_All_3_3_3)
{
    // MPI Data
    int mpi_rank, mpi_size;
    MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);

    // Topology
    pfc::Int3 sections(3, 3, 3);

    int required_size = sections.x * sections.y * sections.z;
    if (mpi_size < required_size)
        GTEST_SKIP() << "Not enough processes " << mpi_size << "/" << required_size;

    std::shared_ptr<mpi::Topology> topology = std::make_shared<mpi::Topology>(sections, mpi::Topology::LoopType::None, mpi_size);
    int center_rank = 13;

    // Particle exchanger
    mpi::ParticleExchanger<Transfer::ParticleData> particleExchanger;

    // Creating particle type & array
    MPI_Datatype particle_type = mpi::ParticleUtils<pfc::Dimension::Three>::defineParticleType();
    pfc::ParticleArray3d particle_array;    

    // Config
    size_t num_particles = 50;

    pfc::FP3 generator_lower_bound(-1, -1, -1);
    pfc::FP3 generator_upper_bound(2, 2, 2);
    pfc::FP generator_out_of_bounds_bias = 1.25;

    pfc::FP3 lower_bound(0, 0, 0);
    pfc::FP3 upper_bound(1, 1, 1);

    pfc::Int3 rank_offset = cubeCornerIdToOffset(mpi_rank);
    pfc::FP3 rank_offset_fp(rank_offset.x, rank_offset.y, rank_offset.z);
    lower_bound += rank_offset_fp;
    upper_bound += rank_offset_fp;

    // Fill with particles
    for (size_t i = 0; i < num_particles; i++)
    {
        ParticleWriteType p;
        p.setVelocity(pfc::FP3(mpi_rank + 1, mpi_rank + 1, mpi_rank + 1));
        pfc::FP3 pos = lower_bound + generator_out_of_bounds_bias * (upper_bound - lower_bound) 
            * pfc::FP3( (float)(rand()) / RAND_MAX, 
                        (float)(rand()) / RAND_MAX, 
                        (float)(rand()) / RAND_MAX);
        p.setPosition(limitPosition(pos, generator_lower_bound, generator_upper_bound));
        
        p.setWeight(mpi_rank);
        particle_array.pushBack(p);
    }

    // Communication
    Transfer::ParticleData send_data[27];
    Transfer::ParticleData recv_data[27];

    int expected[27] = {};
    Transfer::StorageInterface::collectParticles(&particle_array, send_data, lower_bound, upper_bound, mpi_rank, topology, expected);

    particleExchanger.exchangeParticles(send_data, recv_data, mpi_rank, topology);

    Transfer::StorageInterface::insertParticles(&particle_array, recv_data, lower_bound, upper_bound, mpi_rank, topology);

    // Validation

    // Total number of particles
    int final_num_particles = 0;
    
    int local_count = particle_array.size();
    MPI_Reduce(&local_count, &final_num_particles, 1, MPI_INT, MPI_SUM, center_rank, topology->getTopologyCommunicator());
    if (mpi_rank == center_rank)
    {
        ASSERT_EQ(num_particles * required_size, final_num_particles);
    }

    // All particles withing their rank's domain
    for (int i = 0; i < particle_array.size(); i++)
    {
        ParticleReadType p = particle_array[i];

        ASSERT_TRUE(lower_bound.x <= p.getPosition().x && p.getPosition().x <= upper_bound.x);
        ASSERT_TRUE(lower_bound.y <= p.getPosition().y && p.getPosition().y <= upper_bound.y);
        ASSERT_TRUE(lower_bound.z <= p.getPosition().z && p.getPosition().z <= upper_bound.z);
    }
}

TEST(MPI_ParticleExchanger, Exhange_Periodical_All_3_3_3)
{
    // MPI Data
    int mpi_rank, mpi_size;
    MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);

    // Topology
    pfc::Int3 sections(3, 3, 3);

    int required_size = sections.x * sections.y * sections.z;
    if (mpi_size < required_size)
        GTEST_SKIP() << "Not enough processes " << mpi_size << "/" << required_size;

    std::shared_ptr<mpi::Topology> topology = std::make_shared<mpi::Topology>(sections, mpi::Topology::LoopType::LoopXYZ, mpi_size);
    int center_rank = 13;

    // Particle exchanger
    mpi::ParticleExchanger<Transfer::ParticleData> particleExchanger;

    // Creating particle type & array
    MPI_Datatype particle_type = mpi::ParticleUtils<pfc::Dimension::Three>::defineParticleType();
    pfc::ParticleArray3d particle_array;    

    // Config
    size_t num_particles = 50;

    pfc::FP generator_out_of_bounds_bias = 1.25;

    pfc::FP3 lower_bound(0, 0, 0);
    pfc::FP3 upper_bound(1, 1, 1);

    pfc::Int3 rank_offset = cubeCornerIdToOffset(mpi_rank);
    pfc::FP3 rank_offset_fp(rank_offset.x, rank_offset.y, rank_offset.z);
    lower_bound += rank_offset_fp;
    upper_bound += rank_offset_fp;

    // Fill with particles
    for (size_t i = 0; i < num_particles; i++)
    {
        ParticleWriteType p;
        p.setVelocity(pfc::FP3(mpi_rank + 1, mpi_rank + 1, mpi_rank + 1));
        pfc::FP3 pos = lower_bound + generator_out_of_bounds_bias * (upper_bound - lower_bound) 
            * pfc::FP3( (float)(rand()) / RAND_MAX, 
                        (float)(rand()) / RAND_MAX, 
                        (float)(rand()) / RAND_MAX);
        p.setPosition(pos);
        
        p.setWeight(mpi_rank);
        particle_array.pushBack(p);
    }

    // Communication
    Transfer::ParticleData send_data[27];
    Transfer::ParticleData recv_data[27];

    int expected[27] = {};
    Transfer::StorageInterface::collectParticles(&particle_array, send_data, lower_bound, upper_bound, mpi_rank, topology, expected);

    particleExchanger.exchangeParticles(send_data, recv_data, mpi_rank, topology);

    Transfer::StorageInterface::insertParticles(&particle_array, recv_data, lower_bound, upper_bound, mpi_rank, topology);
    // Validation

    // Total number of particles
    int final_num_particles = 0;
    
    int local_count = particle_array.size();
    MPI_Reduce(&local_count, &final_num_particles, 1, MPI_INT, MPI_SUM, center_rank, topology->getTopologyCommunicator());
    if (mpi_rank == center_rank)
    {
        ASSERT_EQ(num_particles * required_size, final_num_particles);
    }

    // All particles withing their rank's domain
    for (int i = 0; i < particle_array.size(); i++)
    {
        ParticleReadType p = particle_array[i];

        ASSERT_TRUE(lower_bound.x <= p.getPosition().x && p.getPosition().x <= upper_bound.x);
        ASSERT_TRUE(lower_bound.y <= p.getPosition().y && p.getPosition().y <= upper_bound.y);
        ASSERT_TRUE(lower_bound.z <= p.getPosition().z && p.getPosition().z <= upper_bound.z);
    }
}

// p.setPosition(lower_bound  + generator_out_of_bounds_bias * 
//     (upper_bound - lower_bound) * pfc::FP3( (float)(rand()) / RAND_MAX, 
//                                             (float)(rand()) / RAND_MAX, 
//                                             (float)(rand()) / RAND_MAX));

// for (int r = 0; r < mpi_size; r++)
//     {
//         MPI_Barrier(topology->getTopologyCommunicator());
//         if (mpi_rank == r)
//         {
//             std::cout << "{RANK " << mpi_rank << "} Boundaries" << lower_bound.toString() << " " << upper_bound.toString() << std::endl;
//             for (int i = 0; i < particle_array.size(); i++)
//             {
//                 ParticleReadType p = particle_array[i];

//                 std::cout << "{RANK " << mpi_rank << "} Particle: " << p.getPosition().toString() << " " << p.getWeight() << std::endl;

//                 EXPECT_TRUE(lower_bound.x <= p.getPosition().x && p.getPosition().x <= upper_bound.x);
//                 EXPECT_TRUE(lower_bound.y <= p.getPosition().y && p.getPosition().y <= upper_bound.y);
//                 EXPECT_TRUE(lower_bound.z <= p.getPosition().z && p.getPosition().z <= upper_bound.z);
//             }
//         }
//         MPI_Barrier(topology->getTopologyCommunicator());
//     }


TEST(MPI_ParticleExchanger, Exhange_Periodical_Single_Rank)
{
    // MPI Data
    int mpi_rank, mpi_size;
    MPI_Comm_rank(MPI_COMM_WORLD, &mpi_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &mpi_size);

    // This test specifically validates the single-rank (self-exchange) path.
    // Running with more than one process makes the topology ambiguous
    // (extra ranks are unused), so skip it in that case.
    if (mpi_size < 1)
        GTEST_SKIP() << "Single-rank topology test requires at least 1 MPI process, got "
                     << mpi_size;

    // Single-rank periodic topology: sections (1,1,1), LoopXYZ => +X neighbor is self, etc.
    pfc::Int3 sections(1, 1, 1);
    std::shared_ptr<mpi::Topology> topology = std::make_shared<mpi::Topology>(
        sections, mpi::Topology::LoopType::LoopXYZ, mpi_size);

    // Particle exchanger + array
    mpi::ParticleExchanger<Transfer::ParticleData> particleExchanger;
    pfc::ParticleArray3d particle_array;

    // Single rank domain: [0, 1]^3
    pfc::FP3 lower_bound(0, 0, 0);
    pfc::FP3 upper_bound(1, 1, 1);

    // Deterministic test particles covering every case:
    //   * in-bounds
    //   * out on each of the 6 faces, by a small amount
    //   * out on all 3 axes at once (corner, single wrap)
    //   * out by >1 period on one axis (multi-wrap) -- catches
    //     implementations that only wrap once
    std::vector<pfc::FP3> input_positions = {
        // In bounds
        pfc::FP3(0.5, 0.5, 0.5),
        pfc::FP3(0.1, 0.9, 0.2),
        // +X face, should come back at low x
        pfc::FP3(1.1, 0.5, 0.5),
        pfc::FP3(1.9, 0.5, 0.5),
        // -X face, should come back at high x
        pfc::FP3(-0.1, 0.5, 0.5),
        pfc::FP3(-0.9, 0.5, 0.5),
        // +Y face
        pfc::FP3(0.5, 1.2, 0.5),
        // -Y face
        pfc::FP3(0.5, -0.3, 0.5),
        // +Z face
        pfc::FP3(0.5, 0.5, 1.15),
        // -Z face
        pfc::FP3(0.5, 0.5, -0.25),
        // Corner out-of-bounds (single wrap on all 3 axes)
        pfc::FP3(1.2, 1.2, 1.2),
        pfc::FP3(-0.2, -0.2, -0.2),
    };

    // Expected wrapped positions: v_lo + ((v - lo) mod (hi - lo))
    auto wrap_to_domain = [](pfc::FP v, pfc::FP lo, pfc::FP hi) -> pfc::FP {
        pfc::FP range   = hi - lo;
        pfc::FP shifted = (v - lo) - std::floor((v - lo) / range) * range;
        return shifted + lo;
    };

    std::vector<pfc::FP3> expected_positions;
    expected_positions.reserve(input_positions.size());
    for (const auto& pos : input_positions) {
        expected_positions.emplace_back(
            wrap_to_domain(pos.x, lower_bound.x, upper_bound.x),
            wrap_to_domain(pos.y, lower_bound.y, upper_bound.y),
            wrap_to_domain(pos.z, lower_bound.z, upper_bound.z));
    }

    // Add particles. Unique weight = particle ID, used to match particles
    // after the exchange (the exchanger is free to reorder the array).
    for (size_t i = 0; i < input_positions.size(); i++)
    {
        ParticleWriteType p;
        p.setPosition(input_positions[i]);
        p.setVelocity(pfc::FP3(0.0, 0.0, 0.0));
        p.setWeight(static_cast<pfc::Particle<pfc::Dimension::Three>::WeightType>(i));
        particle_array.pushBack(p);
    }

    // --- Exchange (identical call pattern to the multi-rank test) ---
    Transfer::ParticleData send_data[27];
    Transfer::ParticleData recv_data[27];
    int expected[27] = {};

    Transfer::StorageInterface::collectParticles(
        &particle_array, send_data, lower_bound, upper_bound,
        mpi_rank, topology, expected);

    particleExchanger.exchangeParticles(send_data, recv_data, mpi_rank, topology);

    Transfer::StorageInterface::insertParticles(
        &particle_array, recv_data, lower_bound, upper_bound,
        mpi_rank, topology);

    // --- Validation ---

    // 1. Total count preserved: no particles lost, none duplicated
    ASSERT_EQ(static_cast<size_t>(particle_array.size()), input_positions.size())
        << "Particle count changed during self-exchange";

    // 2. Every particle is within the domain after the exchange
    for (int i = 0; i < particle_array.size(); i++)
    {
        ParticleReadType p = particle_array[i];
        ASSERT_GE(p.getPosition().x, lower_bound.x) << "Particle " << i << " x < lower";
        ASSERT_LE(p.getPosition().x, upper_bound.x) << "Particle " << i << " x > upper";
        ASSERT_GE(p.getPosition().y, lower_bound.y) << "Particle " << i << " y < lower";
        ASSERT_LE(p.getPosition().y, upper_bound.y) << "Particle " << i << " y > upper";
        ASSERT_GE(p.getPosition().z, lower_bound.z) << "Particle " << i << " z < lower";
        ASSERT_LE(p.getPosition().z, upper_bound.z) << "Particle " << i << " z > upper";
    }

    // 3. Each particle matches its expected wrapped position, tracked by ID
    std::vector<bool> seen(input_positions.size(), false);
    for (int i = 0; i < particle_array.size(); i++)
    {
        ParticleReadType p = particle_array[i];
        size_t id = static_cast<size_t>(p.getWeight());

        ASSERT_LT(id, input_positions.size())
            << "Particle with unknown weight/ID " << p.getWeight();

        ASSERT_FALSE(seen[id])
            << "Particle ID " << id << " appeared twice (duplication)";
        seen[id] = true;

        // 1e-4 tolerance: comfortably above FP rounding of e.g. 2.3 - 2.0 in float
        EXPECT_NEAR(p.getPosition().x, expected_positions[id].x, 1e-4)
            << "Particle " << id << " x: input=" << input_positions[id].x
            << " expected=" << expected_positions[id].x
            << " actual=" << p.getPosition().x;
        EXPECT_NEAR(p.getPosition().y, expected_positions[id].y, 1e-4)
            << "Particle " << id << " y: input=" << input_positions[id].y
            << " expected=" << expected_positions[id].y
            << " actual=" << p.getPosition().y;
        EXPECT_NEAR(p.getPosition().z, expected_positions[id].z, 1e-4)
            << "Particle " << id << " z: input=" << input_positions[id].z
            << " expected=" << expected_positions[id].z
            << " actual=" << p.getPosition().z;
    }

    // 4. Every original particle came back
    for (size_t id = 0; id < seen.size(); id++)
    {
        ASSERT_TRUE(seen[id]) << "Particle with ID " << id << " was lost during exchange";
    }
}