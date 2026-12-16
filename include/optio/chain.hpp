#pragma once
// Reading an option chain: one quote per line of comma separated text, with the columns
// strike, type, expiry, bid and ask named by a header line. The implied vol of each quote's mid
// price comes from implied_vol_batch.
//
// These functions parse one line held in memory. Reading the file is left to the caller, so the
// library still does no I/O. Nothing here allocates.

#include <cstddef>
#include <string_view>

#include "optio/types.hpp"

namespace optio {

/// One row of a chain. Spot, rate and dividend are the same for every row and come from the
/// caller, not the file.
struct ChainQuote {
  OptionType type = OptionType::Call;
  double strike = 0.0;
  double expiry = 0.0;  ///< in years
  double bid = 0.0;
  double ask = 0.0;
};

/// Which field of a row holds each column, counted from 0, and how many fields a row has.
struct ChainLayout {
  int strike = -1;
  int type = -1;
  int expiry = -1;
  int bid = -1;
  int ask = -1;
  int fields = 0;
};

/// Longest line the parser accepts, and the most fields a line may have.
inline constexpr std::size_t kMaxChainLine = 4096;
inline constexpr int kMaxChainFields = 64;

/// True for a line to skip: empty, only spaces and tabs, or a comment whose first non blank
/// character is '#'. A trailing '\r' counts as a blank, so files with CRLF line ends work.
[[nodiscard]] bool is_chain_comment(std::string_view line) noexcept;

/// Reads the header line. Fields are split on ',' and trimmed of spaces, tabs and '\r', and
/// names are matched without regard to case. The five names strike, type, expiry, bid and ask
/// must each appear exactly once, in any order. Other columns are allowed and ignored.
/// Returns false, leaving out unchanged, if a name is missing or repeated, or the line is
/// longer than kMaxChainLine or has more than kMaxChainFields fields.
[[nodiscard]] bool parse_chain_header(std::string_view line, ChainLayout& out) noexcept;

/// Reads one quote. The line must have exactly layout.fields fields. The type is call, put, c
/// or p in any case. Strike, expiry, bid and ask are decimal numbers as strtod reads them in
/// the C locale, and the whole trimmed field must be the number. Returns false, leaving out
/// unchanged, if any of that fails. Values are not range checked here. An invalid contract or
/// quote becomes InvalidInput when it is solved.
[[nodiscard]] bool parse_chain_row(std::string_view line, const ChainLayout& layout,
                                   ChainQuote& out) noexcept;

/// (bid + ask) / 2 when 0 <= bid <= ask and ask is finite, otherwise NaN, which
/// implied_vol_batch reports as InvalidInput. A crossed or negative quote has no meaningful mid.
[[nodiscard]] double chain_mid(double bid, double ask) noexcept;

}  // namespace optio
