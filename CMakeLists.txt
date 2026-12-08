cmake_minimum_required(VERSION 3.14)
project(GyroRank VERSION 0.2.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_library(gyro_rank INTERFACE)
target_include_directories(gyro_rank INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

add_executable(gyro_rank_demo examples/demo.cpp)
target_link_libraries(gyro_rank_demo PRIVATE gyro_rank)

if(MSVC)
    target_compile_options(gyro_rank_demo PRIVATE /O2 /W4)
else()
    target_compile_options(gyro_rank_demo PRIVATE -O3 -Wall -Wextra -march=native)
endif()

add_executable(gyro_rank_identity tests/identity.cpp)
target_link_libraries(gyro_rank_identity PRIVATE gyro_rank)
if(MSVC)
    target_compile_options(gyro_rank_identity PRIVATE /O2 /W4)
else()
    target_compile_options(gyro_rank_identity PRIVATE -O2 -Wall -Wextra)
endif()

add_executable(gyro_rank_front_cert tests/front_cert.cpp)
target_link_libraries(gyro_rank_front_cert PRIVATE gyro_rank)
if(MSVC)
    target_compile_options(gyro_rank_front_cert PRIVATE /O2 /W4)
else()
    target_compile_options(gyro_rank_front_cert PRIVATE -O2 -Wall -Wextra)
endif()

add_executable(emit_front_cert tools/emit_front_cert.cpp)
target_link_libraries(emit_front_cert PRIVATE gyro_rank)
if(MSVC)
    target_compile_options(emit_front_cert PRIVATE /O2 /W4)
else()
    target_compile_options(emit_front_cert PRIVATE -O2 -Wall -Wextra)
endif()

add_executable(check_front tools/check_front.cpp)
target_include_directories(check_front PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
if(MSVC)
    target_compile_options(check_front PRIVATE /O2 /W4)
else()
    target_compile_options(check_front PRIVATE -O2 -Wall -Wextra)
endif()

add_executable(gyro_rank_dominance_accept tests/dominance_accept.cpp)
target_link_libraries(gyro_rank_dominance_accept PRIVATE gyro_rank)
target_compile_definitions(gyro_rank_dominance_accept PRIVATE
    PRYM_BOOK_CSV="${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/prym_book.csv")
if(MSVC)
    target_compile_options(gyro_rank_dominance_accept PRIVATE /O2 /W4)
else()
    target_compile_options(gyro_rank_dominance_accept PRIVATE -O2 -Wall -Wextra)
endif()

enable_testing()
add_test(NAME identity COMMAND gyro_rank_identity)
add_test(NAME front_cert COMMAND gyro_rank_front_cert)
add_test(NAME dominance_accept COMMAND gyro_rank_dominance_accept)

add_executable(gyro_rank_housing_tie tests/housing_tie.cpp)
target_link_libraries(gyro_rank_housing_tie PRIVATE gyro_rank)
target_compile_definitions(gyro_rank_housing_tie PRIVATE
    HOUSING_CSV="${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/housing_10k_capped.csv")
if(MSVC)
    target_compile_options(gyro_rank_housing_tie PRIVATE /O2 /W4)
else()
    target_compile_options(gyro_rank_housing_tie PRIVATE -O2 -Wall -Wextra)
endif()
add_test(NAME housing_tie COMMAND gyro_rank_housing_tie)

include(GNUInstallDirs)
install(TARGETS gyro_rank EXPORT GyroRankTargets)
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(EXPORT GyroRankTargets
    FILE GyroRankTargets.cmake
    NAMESPACE GyroRank::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/GyroRank
)

include(CMakePackageConfigHelpers)
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/GyroRankConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
)
