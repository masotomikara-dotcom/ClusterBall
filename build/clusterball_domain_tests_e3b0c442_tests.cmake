add_test([=[RandomEngine.SameSeedProducesSameSequence]=]  /data/data/com.termux/files/home/ClusterBall/build/clusterball_domain_tests [==[--gtest_filter=RandomEngine.SameSeedProducesSameSequence]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[RandomEngine.SameSeedProducesSameSequence]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/data/data/com.termux/files/home/ClusterBall/build/clusterball_domain_tests]==]
    DEF_SOURCE_LINE [==[/data/data/com.termux/files/home/ClusterBall/tests/unit/test_domains.cpp:12]==]
    WORKING_DIRECTORY [==[/data/data/com.termux/files/home/ClusterBall/build]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    
)
add_test([=[VelocityInitializer.ZeroTemperatureClearsAllVelocities]=]  /data/data/com.termux/files/home/ClusterBall/build/clusterball_domain_tests [==[--gtest_filter=VelocityInitializer.ZeroTemperatureClearsAllVelocities]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[VelocityInitializer.ZeroTemperatureClearsAllVelocities]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/data/data/com.termux/files/home/ClusterBall/build/clusterball_domain_tests]==]
    DEF_SOURCE_LINE [==[/data/data/com.termux/files/home/ClusterBall/tests/unit/test_domains.cpp:19]==]
    WORKING_DIRECTORY [==[/data/data/com.termux/files/home/ClusterBall/build]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    
)
add_test([=[VelocityInitializer.PositiveTemperatureSetsTargetAndRemovesCenterOfMassMotion]=]  /data/data/com.termux/files/home/ClusterBall/build/clusterball_domain_tests [==[--gtest_filter=VelocityInitializer.PositiveTemperatureSetsTargetAndRemovesCenterOfMassMotion]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[VelocityInitializer.PositiveTemperatureSetsTargetAndRemovesCenterOfMassMotion]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/data/data/com.termux/files/home/ClusterBall/build/clusterball_domain_tests]==]
    DEF_SOURCE_LINE [==[/data/data/com.termux/files/home/ClusterBall/tests/unit/test_domains.cpp:30]==]
    WORKING_DIRECTORY [==[/data/data/com.termux/files/home/ClusterBall/build]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    
)
add_test([=[StateStore.RoundTripsAtomDataAndInitializationMetadata]=]  /data/data/com.termux/files/home/ClusterBall/build/clusterball_domain_tests [==[--gtest_filter=StateStore.RoundTripsAtomDataAndInitializationMetadata]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[StateStore.RoundTripsAtomDataAndInitializationMetadata]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/data/data/com.termux/files/home/ClusterBall/build/clusterball_domain_tests]==]
    DEF_SOURCE_LINE [==[/data/data/com.termux/files/home/ClusterBall/tests/unit/test_domains.cpp:48]==]
    WORKING_DIRECTORY [==[/data/data/com.termux/files/home/ClusterBall/build]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    
)
add_test([=[SimulationRuntime.RunningStatePerformsRepeatedIntegrationSteps]=]  /data/data/com.termux/files/home/ClusterBall/build/clusterball_domain_tests [==[--gtest_filter=SimulationRuntime.RunningStatePerformsRepeatedIntegrationSteps]==] --gtest_also_run_disabled_tests)
set_tests_properties([=[SimulationRuntime.RunningStatePerformsRepeatedIntegrationSteps]=]
  PROPERTIES
    
    _CMAKE_TEST_BUILD_DEPENDS [==[/data/data/com.termux/files/home/ClusterBall/build/clusterball_domain_tests]==]
    DEF_SOURCE_LINE [==[/data/data/com.termux/files/home/ClusterBall/tests/unit/test_domains.cpp:73]==]
    WORKING_DIRECTORY [==[/data/data/com.termux/files/home/ClusterBall/build]==]
    SKIP_REGULAR_EXPRESSION [==[\[  SKIPPED \]]==]
    
)
set(clusterball_domain_tests_TESTS [==[RandomEngine.SameSeedProducesSameSequence]==] [==[VelocityInitializer.ZeroTemperatureClearsAllVelocities]==] [==[VelocityInitializer.PositiveTemperatureSetsTargetAndRemovesCenterOfMassMotion]==] [==[StateStore.RoundTripsAtomDataAndInitializationMetadata]==] [==[SimulationRuntime.RunningStatePerformsRepeatedIntegrationSteps]==])
