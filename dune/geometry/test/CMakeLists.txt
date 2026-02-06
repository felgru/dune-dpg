if(dune-common_VERSION VERSION_GREATER_EQUAL 2.12)
  link_libraries(Dune::DPG)
endif()

dune_add_test(SOURCES test-subsampledquadrature.cc
              LABELS nompi)
