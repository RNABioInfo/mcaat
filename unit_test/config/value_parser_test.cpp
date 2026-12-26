#include "mcaat/config/value_parser.h"

#include <stdexcept>

#include <gtest/gtest.h>

using namespace value_parser;

TEST(ParseCount, AcceptsWholeNumbers) {
    EXPECT_EQ(parse_count("--n", "0"), 0u);
    EXPECT_EQ(parse_count("--n", "42"), 42u);
}

// --thread fix: std::stoul accepted all of these.
TEST(ParseCount, RejectsTextThatIsNotEntirelyANumber) {
    for (const char* text : {"", "4x", "-1", "+4", " 4", "4 ", "4.5", "abc", "99999999999999999999999"})
        EXPECT_THROW(parse_count("--threads", text), std::runtime_error) << "'" << text << "'";
}

TEST(ParseCount, EnforcesTheMinimum) {
    EXPECT_THROW(parse_count("--threads", "0", 1), std::runtime_error);
    EXPECT_EQ(parse_count("--threads", "1", 1), 1u);
}

TEST(ParseCount, ErrorNamesTheOptionAndTheValue) {
    try {
        parse_count("--threads", "4x");
        FAIL();
    } catch (const std::runtime_error& e) {
        EXPECT_NE(std::string(e.what()).find("--threads"), std::string::npos);
        EXPECT_NE(std::string(e.what()).find("4x"), std::string::npos);
    }
}

TEST(ParseLength, RejectsValuesBeyondInt) {
    EXPECT_EQ(parse_length("--n", "2147483647"), 2147483647);
    EXPECT_THROW(parse_length("--n", "2147483648"), std::runtime_error);
}

TEST(ParseBool, AcceptsCommonSpellings) {
    for (const char* text : {"true", "TRUE", "1", "yes", "on"}) EXPECT_TRUE(parse_bool("--b", text)) << text;
    for (const char* text : {"false", "False", "0", "no", "off"}) EXPECT_FALSE(parse_bool("--b", text)) << text;
}

TEST(ParseBool, RejectsEverythingElse) {
    for (const char* text : {"", "ture", "2"}) EXPECT_THROW(parse_bool("--b", text), std::runtime_error) << text;
}

TEST(ParseMemory, ConvertsUnitsToGb) {
    EXPECT_DOUBLE_EQ(parse_memory_gb("--ram", "8"), 8.0);
    EXPECT_DOUBLE_EQ(parse_memory_gb("--ram", "1.5G"), 1.5);
    EXPECT_DOUBLE_EQ(parse_memory_gb("--ram", "2048m"), 2.0);
    EXPECT_DOUBLE_EQ(parse_memory_gb("--ram", "1048576K"), 1.0);
    EXPECT_DOUBLE_EQ(parse_memory_gb("--ram", "1073741824B"), 1.0);
}

TEST(ParseMemory, RejectsInvalidText) {
    for (const char* text : {"", "G", ".", "4T", "4GB", "-4G", "1.2.3G"})
        EXPECT_THROW(parse_memory_gb("--ram", text), std::runtime_error) << text;
}

// F9: gigabytes were passed where bytes are expected.
TEST(GbToBytes, ConvertsToBytes) {
    EXPECT_EQ(gb_to_bytes(1.0), 1073741824u);
    EXPECT_EQ(gb_to_bytes(7.5), 8053063680u);
    EXPECT_EQ(gb_to_bytes(1024.0), 1099511627776u);
    EXPECT_EQ(gb_to_bytes(0.0), 0u);
}
