# CMake generated Testfile for 
# Source directory: /data/data/com.termux/files/home/ClusterBall
# Build directory: /data/data/com.termux/files/home/ClusterBall/build
# 
# This file includes the relevant testing commands required for 
# testing this directory and lists subdirectories to be tested as well.
include("/data/data/com.termux/files/home/ClusterBall/build/clusterball_domain_tests_e3b0c442_include.cmake")
add_test(clusterball_session_tests "/data/data/com.termux/files/home/ClusterBall/build/clusterball_session_tests")
set_tests_properties(clusterball_session_tests PROPERTIES  _CMAKE_TEST_BUILD_DEPENDS "/data/data/com.termux/files/home/ClusterBall/build/clusterball_session_tests" _BACKTRACE_TRIPLES "/data/data/com.termux/files/home/ClusterBall/CMakeLists.txt;65;add_test;/data/data/com.termux/files/home/ClusterBall/CMakeLists.txt;0;")
subdirs("_deps/cli11-build")
subdirs("_deps/googletest-build")
