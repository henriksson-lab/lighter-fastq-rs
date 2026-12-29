// glibc's rand() and srand(), for building upstream Lighter on other platforms.
// Lighter's sampling depends on the sequence, and the Rust port follows Linux.
#pragma once
#include <stdint.h>
#include <stdlib.h>

struct GlibcRand
{
	uint32_t state[31] ;
	int front, rear ;

	GlibcRand() { seed( 1 ) ; }
	void seed( unsigned int s )
	{
		int64_t word ;
		state[0] = s ? s : 1 ;
		word = (int32_t)state[0] ;
		for ( int i = 1 ; i < 31 ; ++i )
		{
			word = 16807 * word % 2147483647 ;
			if ( word < 0 )
				word += 2147483647 ;
			state[i] = word ;
		}
		front = 3 ;
		rear = 0 ;
		for ( int i = 0 ; i < 310 ; ++i )
			next() ;
	}
	int next()
	{
		uint32_t value = state[front] += state[rear] ;
		front = ( front + 1 ) % 31 ;
		rear = ( rear + 1 ) % 31 ;
		return value >> 1 ;
	}
} ;

inline GlibcRand &GlibcRandState()
{
	static GlibcRand state ;
	return state ;
}
inline int GlibcRandNext() { return GlibcRandState().next() ; }
inline void GlibcRandSeed( unsigned int s ) { GlibcRandState().seed( s ) ; }

#undef RAND_MAX
#define RAND_MAX 2147483647
#define rand GlibcRandNext
#define srand GlibcRandSeed
