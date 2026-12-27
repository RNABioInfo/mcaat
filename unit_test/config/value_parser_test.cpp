#include "config/value_parser.h"

#include <gtest/gtest.h>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace mcaat {

TEST(ValueParser, ParseCountAcceptsWholeNumbers) {
    EXPECT_EQ(ParseCount("--n", "0"), 0u);
    EXPECT_EQ(ParseCount("--n", "42"), 42u);
}

// --thread fix: std::stoul accepted all of these.
TEST(ValueParser, ParseCountRejectsTextThatIsNotEntirelyANumber) {
    for (const char* const text :
         {"", "4x", "-1", "+4", " 4", "4 ", "4.5", "abc", "99999999999999999999999"}) {
        EXPECT_THROW(ParseCount("--threads", text), std::runtime_error) << "'" << text << "'";
    }
}

TEST(ValueParser, ParseCountEnforcesTheMinimum) {
    EXPECT_THROW(ParseCount("--threads", "0", 1), std::runtime_error);
    EXPECT_EQ(ParseCount("--threads", "1", 1), 1u);
}

TEST(ValueParser, ErrorNamesTheOptionAndTheValue) {
    try {
        ParseCount("--threads", "4x");
        FAIL();
    } catch (const std::runtime_error& e) {
        EXPECT_NE(std::string(e.what()).find("--threads"), std::string::npos);
        EXPECT_NE(std::string(e.what()).find("4x"), std::string::npos);
    }
}

TEST(ValueParser, ParseLengthRejectsValuesBeyondInt) {
    EXPECT_EQ(ParseLength("--n", "2147483647"), 2147483647);
    EXPECT_THROW(ParseLength("--n", "2147483648"), std::runtime_error);
}

TEST(ValueParser, ParseBoolAcceptsCommonSpellings) {
    for (const char* const text : {"true", "TRUE", "1", "yes", "on"}) {
        EXPECT_TRUE(ParseBool("--b", text)) << text;
    }
    for (const char* const text : {"false", "False", "0", "no", "off"}) {
        EXPECT_FALSE(ParseBool("--b", text)) << text;
    }
}

TEST(ValueParser, ParseBoolRejectsEverythingElse) {
    for (const char* const text : {"", "ture", "2"}) {
        EXPECT_THROW(ParseBool("--b", text), std::runtime_error) << text;
    }
}

TEST(ValueParser, ParseMemoryGbConvertsUnits) {
    EXPECT_DOUBLE_EQ(ParseMemoryGb("--ram", "8"), 8.0);
    EXPECT_DOUBLE_EQ(ParseMemoryGb("--ram", "1.5G"), 1.5);
    EXPECT_DOUBLE_EQ(ParseMemoryGb("--ram", "2048m"), 2.0);
    EXPECT_DOUBLE_EQ(ParseMemoryGb("--ram", "1048576K"), 1.0);
    EXPECT_DOUBLE_EQ(ParseMemoryGb("--ram", "1073741824B"), 1.0);
}

TEST(ValueParser, ParseMemoryGbRejectsInvalidText) {
    for (const char* const text : {"", "G", ".", "4T", "4GB", "-4G", "1.2.3G"}) {
        EXPECT_THROW(ParseMemoryGb("--ram", text), std::runtime_error) << text;
    }
}

TEST(ValueParser, ReadKeyValuesSkipsCommentsAndNormalizesKeys) {
    std::istringstream in("# only a comment\n a_b = 1 = 2 # note\n\nno separator\nc=//x\n");
    const std::vector<KeyValue> entries = ReadKeyValues(in, {{"#", "//"}, " "});
    ASSERT_EQ(entries.size(), 2u);
    EXPECT_EQ(entries[0].key, "a-b");
    EXPECT_EQ(entries[0].value, "1 = 2");
    EXPECT_EQ(entries[1].key, "c");
    EXPECT_EQ(entries[1].value, "");
}

// F9: gigabytes were passed where bytes are expected.
TEST(ValueParser, GbToBytesConverts) {
    EXPECT_EQ(GbToBytes(1.0), 1073741824u);
    EXPECT_EQ(GbToBytes(7.5), 8053063680u);
    EXPECT_EQ(GbToBytes(1024.0), 1099511627776u);
    EXPECT_EQ(GbToBytes(0.0), 0u);
}

}  // namespace mcaat
