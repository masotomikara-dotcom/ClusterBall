#include "include/initialization/velocity_initializer.hpp"
#include "include/random/random_engine.hpp"
#include "include/simulation/runtime.hpp"
#include "include/simulation/state_store.hpp"
#include "include/thermodynamics/temperature.hpp"
#include "include/cal/calculator.hpp"
#include <gtest/gtest.h>
#include <cmath>
#include <filesystem>
#include <string>

TEST(RandomEngine, SameSeedProducesSameSequence) {
    cb::RandomEngine first;
    cb::RandomEngine second;
    first.seed(123456);
    second.seed(123456);
    for (int i = 0; i < 100; ++i) EXPECT_EQ(first.next(), second.next());
}
TEST(VelocityInitializer, ZeroTemperatureClearsAllVelocities) {
    cb::System system;
    system.addAtom(1, 0, {0.0, 0.0, 0.0}, {1.0, 2.0, 3.0});
    cb::RandomEngine random;
    random.seed(7);
    ASSERT_TRUE(cb::initializeVelocities(system, 0.0, random));
    const cb::AtomData& atoms = system.data();
    EXPECT_DOUBLE_EQ(atoms.velX[0], 0.0);
    EXPECT_DOUBLE_EQ(atoms.velY[0], 0.0);
    EXPECT_DOUBLE_EQ(atoms.velZ[0], 0.0);
}
TEST(VelocityInitializer, PositiveTemperatureSetsTargetAndRemovesCenterOfMassMotion) {
    cb::System system;
    system.addAtom(1, 0, {0.0, 0.0, 0.0});
    system.addAtom(1, 0, {4.0, 0.0, 0.0});
    cb::RandomEngine random;
    random.seed(42);
    ASSERT_TRUE(cb::initializeVelocities(system, 300.0, random));
    const cb::AtomData& atoms = system.data();
    const double px = atoms.mass[0] * atoms.velX[0] + atoms.mass[1] * atoms.velX[1];
    const double py = atoms.mass[0] * atoms.velY[0] + atoms.mass[1] * atoms.velY[1];
    const double pz = atoms.mass[0] * atoms.velZ[0] + atoms.mass[1] * atoms.velZ[1];
    EXPECT_NEAR(px, 0.0, 1e-12);
    EXPECT_NEAR(py, 0.0, 1e-12);
    EXPECT_NEAR(pz, 0.0, 1e-12);
    const double kineticEnergy = 0.005 * atoms.mass[0] * (atoms.velX[0] * atoms.velX[0] + atoms.velY[0] * atoms.velY[0] + atoms.velZ[0] * atoms.velZ[0]) +
        0.005 * atoms.mass[1] * (atoms.velX[1] * atoms.velX[1] + atoms.velY[1] * atoms.velY[1] + atoms.velZ[1] * atoms.velZ[1]);
    EXPECT_NEAR(cb::calculateTemperature(system, kineticEnergy), 300.0, 1e-10);
}
TEST(StateStore, RoundTripsAtomDataAndInitializationMetadata) {
    const auto path = std::filesystem::temp_directory_path() / "clusterball-state-test.bin";
    cb::StateStore store(path);
    std::error_code ignored;
    std::filesystem::remove(path, ignored);
    cb::PersistedState state;
    state.seed = 9876;
    state.initialized = true;
    state.system.addAtom(1, 0, {1.0, 2.0, 3.0}, {0.1, 0.2, 0.3}, -0.25);
    state.system.data().dipX[0] = 4;
    state.system.data().dipY[0] = -5;
    state.system.data().dipZ[0] = 6;
    std::string error;
    ASSERT_TRUE(store.save(state, error)) << error;
    cb::PersistedState restored;
    ASSERT_TRUE(store.load(restored, error)) << error;
    ASSERT_EQ(restored.system.size(), 1);
    EXPECT_TRUE(restored.initialized);
    EXPECT_EQ(restored.seed, 9876);
    EXPECT_DOUBLE_EQ(restored.system.data().posY[0], 2.0);
    EXPECT_DOUBLE_EQ(restored.system.data().velZ[0], 0.3);
    EXPECT_DOUBLE_EQ(restored.system.data().charge[0], -0.25);
    EXPECT_EQ(restored.system.data().dipY[0], -5);
    std::filesystem::remove(path, ignored);
}
TEST(SimulationRuntime, RunningStatePerformsRepeatedIntegrationSteps) {
    cb::System system;
    system.addAtom(1, 0, {0.0, 0.0, 0.0});
    system.addAtom(1, 0, {4.0, 0.0, 0.0});
    cb::RandomEngine random;
    random.seed(3);
    ASSERT_TRUE(cb::initializeVelocities(system, 0.0, random));
    cb::Calculator calculator(0.5, 3.0, 8.0, 1.0);
    cb::Dynamics dynamics(calculator);
    cb::SimulationSession session(system, dynamics);
    double pe = 0.0;
    double ke = 0.0;
    ASSERT_TRUE(session.initialize(&pe, &ke));
    session.start();
    std::uint64_t checks = 0;
    const cb::RuntimeResult result = cb::runContinuous(session, 0.0001, [&]() { return ++checks > 5; }, {}, 0);
    EXPECT_FALSE(result.failed);
    EXPECT_TRUE(result.stopRequested);
    EXPECT_EQ(result.steps, 5);
    EXPECT_EQ(session.getStepCount(), 5);
    EXPECT_EQ(session.getState(), cb::SessionState::Paused);
}
