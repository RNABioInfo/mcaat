#include "commands/application.h"

#include <gtest/gtest.h>
#include <string>
#include <utility>
#include <vector>

#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

using Arguments = std::vector<std::string>;

/// Result of running a command line.
struct Outcome {
    int exit_code;
    std::string error;
    std::string output;
};

Outcome RunCommand(Arguments arguments) {
    arguments.insert(arguments.begin(), "mcaat");
    CommandLine command_line(std::move(arguments));
    const CapturedOutput output;
    testing::internal::CaptureStderr();
    const int exit_code = RunApplication(command_line.Argc(), command_line.Argv());
    return {exit_code, testing::internal::GetCapturedStderr(), output.Text()};
}

}  // namespace

TEST(Application, HelpSucceeds) {
    for (const Arguments& arguments : std::vector<Arguments>{
             {"--help"}, {"detect-cas-genes", "--help"}, {"phage-curate", "--help"}}) {
        const Outcome outcome = RunCommand(arguments);
        EXPECT_EQ(outcome.exit_code, 0);
        EXPECT_NE(outcome.output.find("Usage"), std::string::npos);
    }
}

TEST(Application, ErrorsGiveANonZeroExitCodeAndAMessage) {
    for (const Arguments& arguments : std::vector<Arguments>{{},
                                                             {"--unknown"},
                                                             {"--graph", "/does/not/exist"},
                                                             {"detect-cas-genes"},
                                                             {"phage-curate", "--unknown"}}) {
        const Outcome outcome = RunCommand(arguments);
        EXPECT_NE(outcome.exit_code, 0);
        EXPECT_FALSE(outcome.error.empty());
    }
}

}  // namespace mcaat
