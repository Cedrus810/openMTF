#include <catch2/catch_test_macros.hpp>
#include <cmath>
#include <limits>
#include <string>

#include "openmtf/command_spec.hpp"
#include "openmtf/render.hpp"
#include "openmtf/result.hpp"

using namespace openmtf;

TEST_CASE("SHA-256 known vectors", "[result][sha256]") {
  CHECK(sha256("") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
  CHECK(sha256("abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
  CHECK(sha256("abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq") ==
        "248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1");
  CHECK(sha256(std::string(1000000, 'a')) == "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0");
}

TEST_CASE("required option values do not consume registered output flags", "[command_spec]") {
  const CommandSpec* modwfn = find_command_spec("modwfn");
  const CommandSpec* geom = find_command_spec("geom");
  REQUIRE(modwfn != nullptr);
  REQUIRE(geom != nullptr);
  const char* write_wfn[] = {"H2O.fch", "--write-wfn", "--json"};
  CHECK_THROWS_AS(collect_arguments(*modwfn, 3, write_wfn, 1), UsageError);
  const char* write_fch[] = {"H2O.fch", "--write-fch", "--json-envelope"};
  CHECK_THROWS_AS(collect_arguments(*modwfn, 3, write_fch, 1), UsageError);
  const char* props[] = {"H2O.fch", "--props", "--json"};
  CHECK_THROWS_AS(collect_arguments(*geom, 3, props, 1), UsageError);
}

TEST_CASE("stable commands register canonical and legacy JSON modes", "[command_spec]") {
  for (const auto& spec : command_specs()) {
    if (spec.status != CommandStatus::stable)
      continue;
    INFO(spec.name);
    REQUIRE(find_option(spec, "--json") != nullptr);
    REQUIRE(find_option(spec, "--json-envelope") != nullptr);
    REQUIRE(find_option(spec, "--json-legacy") != nullptr);
  }
  const CommandSpec& func = *find_command_spec("func");
  const char* conflict[] = {"x.wfn", "--func", "1", "--xyz", "0", "0", "0", "--json", "--json-legacy"};
  CHECK_THROWS_AS(collect_arguments(func, 9, conflict, 1), UsageError);
}

TEST_CASE("func JSON keeps legacy non-finite tokens but envelope is strict JSON", "[result][render]") {
  Result<FuncResult> result;
  result.meta.command = "func";
  result.meta.input_path = "synthetic.wfn";
  result.meta.input_sha256 = sha256("synthetic");
  result.value.func = 1;
  result.value.values.resize(3);
  result.value.values << 1.0, std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity();
  result.diagnostics.push_back({DiagnosticSeverity::warning, "nonfinite_value", "result.values[1] is NaN"});
  result.diagnostics.push_back({DiagnosticSeverity::warning, "nonfinite_value", "result.values[2] is infinite"});

  const std::string legacy = render_json(result, JsonMode::legacy);
  CHECK(legacy.find("NaN") != std::string::npos);
  CHECK(legacy.find("Infinity") != std::string::npos);

  const std::string envelope = render_json(result, JsonMode::envelope);
  CHECK(envelope.find("\"schema_version\":1") != std::string::npos);
  CHECK(envelope.find("\"values\":[1,null,null]") != std::string::npos);
  CHECK(envelope.find("\"status\":\"ok_with_warnings\"") != std::string::npos);
  CHECK(envelope.find("\"code\":\"nonfinite_value\"") != std::string::npos);
}
