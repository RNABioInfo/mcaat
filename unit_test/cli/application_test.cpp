#include "mcaat/cli/application.h"

#include <vector>

#include <gtest/gtest.h>

#include "support/test_support.h"

namespace {

struct Outcome {
    int exit_code;
    std::string error;
    std::string output;
};

Outcome run(std::vector<std::string> arguments) {
    arguments.insert(arguments.begin(), "mcaat");
    std::vector<char*> argv;
    for (auto& argument : arguments) argv.push_back(argument.data());
    test_support::CapturedOutput output;
    testing::internal::CaptureStderr();
    const int exit_code = run_application(static_cast<int>(argv.size()), argv.data());
    return {exit_code, testing::internal::GetCapturedStderr(), output.text()};
}

}  // namespace

TEST(Application, HelpSucceeds) {
    for (const std::vector<std::string>& arguments : std::vector<std::vector<std::string>>{
             {"--help"}, {"detect-cas-genes", "--help"}, {"phage-curate", "--help"}}) {
        const auto outcome = run(arguments);
        EXPECT_EQ(outcome.exit_code, 0);
        EXPECT_NE(outcome.output.find("Usage"), std::string::npos);
    }
}

TEST(Application, ErrorsGiveANonZeroExitCodeAndAMessage) {
    for (const std::vector<std::string>& arguments : std::vector<std::vector<std::string>>{
             {}, {"--unknown"}, {"--graph", "/does/not/exist"}, {"detect-cas-genes"}, {"phage-curate", "--unknown"}}) {
        const auto outcome = run(arguments);
        EXPECT_NE(outcome.exit_code, 0);
        EXPECT_FALSE(outcome.error.empty());
    }
}
