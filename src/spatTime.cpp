// Copyright (c) 2018-2026  Robert J. Hijmans
//
// This file is part of the "spat" library.
//
// spat is free software: you can redistribute it and/or modify it
// under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 2 of the License, or
// (at your option) any later version.
//
// spat is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with spat. If not, see <http://www.gnu.org/licenses/>.

#include <algorithm>
#include <vector>
#include <string>
#include <cmath>
#include "string_utils.h"
#include "spatTime.h"


bool isleap(const long &year) {
	return (year % 4 == 0) && ((year % 400 == 0) || (year % 100 != 0 ));
}


// Day correction for the "standard" (mixed Julian/Gregorian) CF calendar.
// When the origin is before the Gregorian reform (1582-10-15), the raw time
// offsets are counted on a Julian calendar, but terra's get_time() uses
// proleptic Gregorian arithmetic.  Return the number of days to subtract
// from the raw offset so that the proleptic Gregorian path gives the
// correct result.  Returns 0 when no correction is needed.
long standard_cal_correction(int year, int month, int day) {
	if (year > 1582) return 0;
	if (year == 1582 && (month > 10 || (month == 10 && day >= 15))) return 0;

	// Julian Day Number – Gregorian
	long a  = (14 - month) / 12;
	long y  = year + 4800L - a;
	long m  = month + 12 * a - 3;
	long jdn_greg = day + (153 * m + 2) / 5 + 365 * y + y / 4 - y / 100 + y / 400 - 32045;

	// Julian Day Number – Julian
	long jdn_jul  = day + (153 * m + 2) / 5 + 365 * y + y / 4 - 32083;

	return jdn_greg - jdn_jul;
}


SpatTime_t yeartime(const long &year) {
	// seconds per year
	// 365 * 24 * 3600 = 31536000
	return isleap(year) ? 31622400 : 31536000;
}


// floor division: rounds towards minus infinity, also for negative a
static inline long long floordiv(long long a, long long b) {
	long long q = a / b;
	if ((a % b != 0) && ((a < 0) != (b < 0))) q--;
	return q;
}

// the number of leap years before `year`, counted from a fixed origin, so
// that the number of leap years in [a, b) is leaps_before(b) - leaps_before(a)
// (proleptic Gregorian, as isleap)
static inline long long leaps_before(long long year) {
	long long y = year - 1;
	return floordiv(y, 4) - floordiv(y, 100) + floordiv(y, 400);
}

// seconds from 1970-01-01 00:00:00 to January 1 of `year`, in constant time
// (the sum of yeartime() over the years in between)
static inline SpatTime_t year_start(long long year) {
	return (365LL * (year - 1970) + leaps_before(year) - leaps_before(1970)) * 86400LL;
}



SpatTime_t get_time(long year, unsigned month, unsigned day, int hr, int min, int sec) {

    static const unsigned mdays[2][12] = {
        {0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334},
        {0, 31, 60, 91, 121, 152, 182, 213, 244, 274, 305, 335}
    };

	if (month > 12) {
		year += (month - 1) / 12;
		month = ((month-1) % 12) + 1;
	}

	// the first day does not count, we start at 1970-01-01
    // 24 * 3600 = 86400
	SpatTime_t time = -86400 + year_start(year);

	if (month == 0) month = 6;
	if (day == 0) day = 15;
	time += (mdays[isleap(year)][month-1] + day) * 86400;
	time += (hr * 3600) + (min * 60) + sec;
    return time;
}


SpatTime_t get_time_str(std::vector<std::string> s, const std::string &calendar) {
	std::vector<long> d(6, 0);
	for (size_t i=0; i<s.size(); i++) {
		d[i] = stol(s[i]);
	}
	return get_time(d[0], d[1], d[2], d[3], d[4], d[5], calendar);
}


std::vector<int> get_date(SpatTime_t x) {

	// seconds per month, shifted one month
    static const unsigned secdays[2][13] = {
		{0, 2678400, 5097600, 7776000, 10368000, 13046400, 15638400, 18316800, 20995200, 23587200, 26265600, 28857600, 31536000},
		{0, 2678400, 5184000, 7862400, 10454400, 13132800, 15724800, 18403200, 21081600, 23673600, 26352000, 28944000, 31622400}
	};

	// the first day does not count, we start at 1970-01-01
	// estimate the year from the mean Gregorian year (146097 days in 400
	// years), then step to the year that holds x (at most a step or two)
	long long lyear = 1970 + floordiv(floordiv(x, 86400) * 400, 146097);
	while (year_start(lyear) > x) lyear--;
	while (year_start(lyear + 1) <= x) lyear++;
	x -= year_start(lyear);
	int year = lyear;
	int month;
	int leap = isleap(year);
	for (month=1; month<13; month++) {
		if (x < (secdays[leap][month])) {
			break;
		}
	}
	x -= secdays[isleap(year)][month-1];

	int day = x / 86400 + 1;
	x = x % 86400;
	int hour = x / 3600;
	x = x % 3600;
	int min = x / 60;
	int sec = x % 60;

	std::vector<int> out= {year, month, day, hour, min, sec};
    return out;
}


/*
std::vector<std::string> splitstr(std::string s, std::string delimiter){
	std::vector<std::string> out;
	size_t pos = 0;
	while ((pos = s.find(delimiter)) != std::string::npos) {
		out.push_back(s.substr(0, pos));
		s.erase(0, pos + delimiter.length());
	}
	out.push_back(s.substr(0, pos));
	return out;
}
*/

void replace_one_char(std::string& s, char from, char to) {
	for (size_t i = 0; i < s.size(); i++) {
		if (s[i] == from) {
			s[i] = to;
		}
	}
}


int getyear(std::string s) {
	int y;
	try {
		y = stoi(s);
	} catch(...) {
		y = 1970;
	}
	return y;
}


std::vector<int> getymd(std::string s) {

//	s = std::regex_replace(s, std::regex("T"), " ");
	lowercase(s);
	replace_one_char(s, 't', ' ');

	size_t ncolon = std::count(s.begin(), s.end(), ':');
	std::vector<std::string> x;
	std::vector<std::string> y;
	if (ncolon > 0) {
		x = strsplit(s, " ");
		s = x[0];
		if (x.size() > 1) {
			x[1].erase(std::remove(x[1].begin(), x[1].end(), 'z'), x[1].end());
			y = strsplit(x[1], ":");
		}
	}

	size_t ndash = std::count(s.begin(), s.end(), '-');
	if (ndash == 2) {
		x = strsplit(s, "-");
	}
	x.insert(x.end(), y.begin(), y.end() );
	std::vector<int> out(x.size());

	try {
		for (size_t i=0; i<out.size(); i++){
			out[i] = std::stoi(x[i]);
		}
		out.resize(6, 0);
	} catch(...) {
		out = std::vector<int>(6);
	}

	return out;
}



SpatTime_t get_time_string(std::string s) {

/*
	std::vector<std::string> ss;
	size_t ncolon = std::count(s.begin(), s.end(), ':');
	if (ncolon > 0) {
		ss = splitstr(s, " ");
		s = ss[0];
	}
	size_t ndash = std::count(s.begin(), s.end(), '-');
	SpatTime_t time = 0;
	if (ndash == 2) {
		ss = splitstr(s, "-");
	} else {
		return time;
	}
*/

	std::vector<int> d = getymd(s);
	return get_time(d[0], d[1], d[2], d[3], d[4], d[5]);

}

SpatTime_t time_from_hour(int syear, int smonth, int sday, int shour, double nhours) {
	SpatTime_t time = get_time(syear, smonth, sday, shour, 0, 0);
	time += nhours * 3600;
	return time;
}

void hours_to_time(std::vector<SpatTime_t> &time, std::string origin) {
	std::vector<int> ymd = getymd(origin);
	SpatTime_t otime = get_time(ymd[0], ymd[1], ymd[2], 0, 0, 0);
	for (SpatTime_t &d : time) d = otime + d * 3600;
}



SpatTime_t time_from_day(int syear, int smonth, int sday, double ndays) {
	SpatTime_t time = get_time(syear, smonth, sday, 0, 0, 0);
	time += ndays * 86400;
	return time;
}



// the middle of the month that is nmonths after the origin month
SpatTime_t time_from_month(int syear, int smonth, double nmonths, const std::string &calendar) {
	if (smonth < 1) smonth = 1; // the origin only has a year
	long long m = (long long) std::floor(nmonths) + smonth - 1;
	long long year = floordiv(m, 12);
	return get_time(syear + year, m - 12 * year + 1, 15, 0, 0, 0, calendar);
}



// ---- calendars --------------------------------------------------------------
//
// Time is stored as the number of seconds since 1970-01-01 00:00:00, counted in
// the calendar of the SpatRasterSource. "" is the standard calendar (see get_time
// and get_date). "360_day" has 12 months of 30 days; "noleap" has no February 29.
// In this way each time step has its own number, the numbers are in order, and
// they have the same spacing as in the file. Use calendar_to_standard to get
// numbers that can be used as a normal date (R Date or POSIXct).

static const int noleap_days[13] = {0, 31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334, 365};

std::string normalize_calendar(std::string calendar) {
	lowercase(calendar);
	if (calendar == "360_day" || calendar == "360 day") return "360_day";
	if (calendar == "noleap" || calendar == "365_day" || calendar == "365 day") return "noleap";
	return "";
}


SpatTime_t get_time(long year, unsigned month, unsigned day, int hr, int min, int sec, const std::string &calendar) {
	if (calendar.empty()) {
		return get_time(year, month, day, hr, min, sec);
	}
	// same conventions as get_time for a missing month or day
	if (month == 0) month = 6;
	if (day == 0) day = 15;
	if (month > 12) {
		year += (month - 1) / 12;
		month = ((month-1) % 12) + 1;
	}
	long long days = (long long) day - 1;
	if (calendar == "360_day") {
		days += (year - 1970) * 360LL + (month - 1) * 30LL;
	} else {
		days += (year - 1970) * 365LL + noleap_days[month-1];
	}
	return days * 86400LL + hr * 3600LL + min * 60LL + sec;
}


std::vector<int> get_date(SpatTime_t x, const std::string &calendar) {
	if (calendar.empty()) {
		return get_date(x);
	}
	long long days = floordiv(x, 86400);
	int secs = x - days * 86400;
	int ndays = (calendar == "360_day") ? 360 : 365;
	long long year = floordiv(days, ndays);
	int day = days - year * ndays;
	int month;
	if (ndays == 360) {
		month = day / 30 + 1;
		day = day % 30 + 1;
	} else {
		for (month=1; month<12; month++) {
			if (day < noleap_days[month]) break;
		}
		day = day - noleap_days[month-1] + 1;
	}
	return {(int)(year + 1970), month, day, secs / 3600, (secs % 3600) / 60, secs % 60};
}


int days_in_month(long year, int month, const std::string &calendar) {
	static const int md[12] = {31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31};
	if (calendar == "360_day") return 30;
	if (month == 2 && calendar.empty() && isleap(year)) return 29;
	return md[month-1];
}


// The same date in another calendar. If that date does not exist, the last day
// of the month is used, and "changed" is set to true.
static SpatTime_t convert_calendar(SpatTime_t x, const std::string &from, const std::string &to, bool &changed) {
	if (is_na_time(x) || from == to) return x;
	std::vector<int> d = get_date(x, from);
	int n = days_in_month(d[0], d[1], to);
	if (d[2] > n) {
		d[2] = n;
		changed = true;
	}
	return get_time(d[0], d[1], d[2], d[3], d[4], d[5], to);
}

bool convert_calendar(std::vector<int64_t> &x, const std::string &from, const std::string &to) {
	bool changed = false;
	if (from != to) {
		for (int64_t &d : x) d = convert_calendar(d, from, to, changed);
	}
	return changed;
}


// n steps (days, hours, minutes or seconds) after the origin (y, m, d, h, m, s)
SpatTime_t time_since(const std::vector<int> &origin, double n, const std::string &step, const std::string &calendar) {
	double s = n;
	if (step == "days") {
		s *= 86400;
	} else if (step == "hours") {
		s *= 3600;
	} else if (step == "minutes") {
		s *= 60;
	}
	SpatTime_t start = get_time(origin[0], origin[1], origin[2], origin[3], origin[4], origin[5], calendar);
	// whole seconds, to avoid losing the time of day to truncation
	return start + std::llround(s);
}


static bool has_time_of_day(double days) {
	double fr = days - std::floor(days);
	return (fr > 1e-6) && (fr < (1.0 - 1e-6));
}

std::vector<int64_t> times_since(const std::string &origin, const std::vector<double> &x, const std::string &step, const std::string &calendar) {
	std::vector<int> ymd = getymd(origin);
	if (step == "days") {
		// if there are only whole days, these are dates and the time of day
		// of the origin is not relevant
		if (std::none_of(x.begin(), x.end(), has_time_of_day)) {
			ymd[3] = ymd[4] = ymd[5] = 0;
		}
	}
	std::vector<int64_t> out;
	out.reserve(x.size());
	for (size_t i=0; i<x.size(); i++) {
		out.push_back(time_since(ymd, x[i], step, calendar));
	}
	return out;
}


// CF allows for alternatives such as "day since", "h since" and "secs since"
std::string normalize_time_units(const std::string &s) {
	size_t pos = s.find(" since ");
	if (pos == std::string::npos) return s;
	std::string u = s.substr(0, pos);
	lrtrim(u);
	if (u == "s" || u == "sec" || u == "secs" || u == "second") {
		u = "seconds";
	} else if (u == "min" || u == "mins" || u == "minute") {
		u = "minutes";
	} else if (u == "h" || u == "hr" || u == "hrs" || u == "hour") {
		u = "hours";
	} else if (u == "d" || u == "day") {
		u = "days";
	} else if (u == "month") {
		u = "months";
	} else if (u == "year" || u == "yr" || u == "yrs") {
		u = "years";
	} else {
		return s;
	}
	return u + s.substr(pos);
}


SpatTime_t parse_time(std::string x, const std::string &calendar) {
	lrtrim(x);
	std::vector<std::string> s = strsplit(x, " ");
	if (s.size() == 1) {
		s = strsplit(x, "T");
	}

	std::vector<std::string> time;
	if ((!s[0].empty()) && (s[0].substr(0, 1) != "-")) {
		time = strsplit(s[0], "-");
	//} else {
	//	time = {s[0]};		
	}
	time.resize(3, "0");

//	if (time.size() == 1) {
//		return stoll(time[0]);
//	} else if (time.size() != 3) {
//		return 0;
//	}

	if (s.size() > 1) {
		std::vector<std::string> secs = strsplit(s[1], ":");
		if (secs.size() == 2) secs.push_back("0");
		if (secs.size() == 3) {
			time.insert(time.end(), secs.begin(), secs.end());
		}
	}

	return get_time_str(time, calendar);
}


std::string normalize_time_zone(const std::string &z) {
	if (z.empty() || z == "GMT" || z == "gmt" || z == "utc") return "UTC";
	return z;
}

std::string unify_time_step(const std::string &a, const std::string &b) {
	if (a == b) return a;
	// Calendar steps stored as unix instants. Combine at the coarsest
	// (lowest common) step: seconds ⊂ days ⊂ yearmonths ⊂ years.
	// "months" (1–12) and "raw" are not on that ladder.
	auto rank = [](const std::string &s) -> int {
		if (s == "seconds" || s.empty()) return 0;
		if (s == "days") return 1;
		if (s == "yearmonths") return 2;
		if (s == "years") return 3;
		return -1;
	};
	int ra = rank(a);
	int rb = rank(b);
	if (ra < 0 || rb < 0) return "";
	int r = (ra > rb) ? ra : rb;
	if (r == 0) return "seconds";
	if (r == 1) return "days";
	if (r == 2) return "yearmonths";
	return "years";
}

std::string unify_time_zone(const std::string &a, const std::string &b) {
	std::string na = normalize_time_zone(a);
	std::string nb = normalize_time_zone(b);
	if (na == nb) return na;
	if (na == "UTC") return nb;
	if (nb == "UTC") return na;
	return "UTC";
}

