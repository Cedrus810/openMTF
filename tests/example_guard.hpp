#pragma once

#include <catch2/catch_test_macros.hpp>
#include <cstdlib>
#include <filesystem>

// Reference tests use the upstream examples, which are intentionally not distributed with openMTF.
// Source-only CI sets OPENMTF_TEST_EXAMPLES to a missing path to verify the skip behaviour.
inline void require_examples() {
  const char* root = std::getenv("OPENMTF_TEST_EXAMPLES");
  if (!root)
    root = OPENMTF_EXAMPLES_DIR;
  if (!std::filesystem::exists(std::filesystem::path(root) / "H2O.fch")) {
    SKIP("set OPENMTF_TEST_EXAMPLES to the Multiwfn examples directory");
  }
}
