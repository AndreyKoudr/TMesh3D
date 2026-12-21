#pragma once

#include "OOctree.h"

// HELPER FUNCTIONS
// ================

/// Iterates over a collection and performs a functor for each element that does not repeat.
template<typename I, typename F>
void for_each_nonrepeating(I begin, I end, F func) {
	auto it = begin;
	while (it != end) {
		auto next = it + 1;

		if (next == end) {
			func(*it);
			return;
		}
		else if (*it != *next) {
			func(*it);
			++it;
		}
		else {
			while (*it == *next)
			{
				++it;
				if (it == end) //!!!!!!
					return;
			}
		}
	}
}

inline static OREAL square(OREAL value) {
	return value * value;
}

inline static OREAL squareSum(const OVECTOR & vector) {
	return (square(vector.X) + square(vector.Y) + square(vector.Z));
}

inline static bool compareVectorByXCoord(const OVECTOR & v0, const OVECTOR & v1) {
	if (v0.X < v1.X)
	{
		return true;
	} else if (v0.X > v1.X)
	{
		return false;
	} else
	{
		return v0.Y < v1.Y;
	}
}

//!!!!!! inline static bool compareVectorByXCoord(const OVECTOR & v0, const OVECTOR & v1) {
//	return v0.X < v1.X;
//}


