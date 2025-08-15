import sys
import numpy as np
import time
import psutil
import os
# CSCI570_Project_Minimum_Jul_14\CSCI570_Project_Minimum_Jul_14\SampleTestCases\input1.txt

def read_file(file_path):
	with open(file_path, 'r') as file:
		lines = file.read().splitlines()
		return ','.join(lines)

def get_alignment_delta(char1, char2):
	x = None
	y = None
	# create alignment matrix
	# ACGT
	mat=[
		[  0,110, 48,94 ], 
		[110,  0,118, 48],
		[ 48,118,  0,110],
		[ 94, 48,110,  0]]

	if char1 == 'A':
		x = 0
	elif char1 == 'C':
		x = 1
	elif char1 == 'G':
		x = 2
	elif char1 == 'T':
		x = 3

	if char2 == 'A':
		y = 0
	elif char2 == 'C':
		y = 1
	elif char2 == 'G':
		y = 2
	elif char2 == 'T':
		y = 3

	# print("char1: ", char1, "\tchar2: ", char2,"\txval: ", x, "\tyval: ",y,"\talignment delta: ", mat[x][y])
	return mat[x][y]

def parse_string(input):
	# TODO: add bounds
	fields = input.split(',')
	s1 = None
	s2 = None
	s1_parsed = None
	s2_parsed = None

	for field in fields:
		# print(field)
		if not field.isdigit() :
			if s1 is None:
				s1 = field
				s1_parsed = field
			elif s2 is None:
				s2 = field
				s2_parsed = field

		elif field.isdigit():
			if s2 is None:
				# insert string into parsed string at respective index
				s1_parsed = s1_parsed[:int(field)+1] + s1_parsed + s1_parsed[int(field)+1:]
				# print(field, "\t", s1_parsed)

			else:
				s2_parsed = s2_parsed[:int(field)+1] + s2_parsed + s2_parsed[int(field)+1:]

	# print("s1: ", s1, "\ts1_parsed: ", s1_parsed)
	# print("s2: ", s2, "\ts2_parsed: ", s2_parsed)
	# print(len(fields) -2)
	# print( len(s1_parsed) == (np.power(2, 4 ) * len(s1)) )
	# print( len(s2_parsed) == (np.power(2, 4 ) * len(s2)) )
	return [s1_parsed, s2_parsed]


def sequence_alignment(sequence, gap_penalty=30, GAP_CHAR="_"):
    import numpy as np

    # Moves
    DIAG, UP, LEFT = 0, 1, 2
    # Tie-breaker order tuned to prefer gaps in s1 first, then s2, then diagonal
    TIE_ORDER = (LEFT, UP, DIAG)

    s1, s2 = sequence[0], sequence[1]
    rows, cols = len(s1) + 1, len(s2) + 1

    dp  = np.zeros((rows, cols), dtype=int)
    ptr = np.full((rows, cols), -1, dtype=int)

    # Initialize borders (global alignment)
    for i in range(1, rows):
        dp[i, 0] = i * gap_penalty
        ptr[i, 0] = UP      # came from above => gap in s2
    for j in range(1, cols):
        dp[0, j] = j * gap_penalty
        ptr[0, j] = LEFT    # came from left  => gap in s1

    # Fill DP with deterministic tie-breaking
    rank = {move: r for r, move in enumerate(TIE_ORDER)}
    for i in range(1, rows):
        for j in range(1, cols):
            x, y = s1[i-1], s2[j-1]
            diag = dp[i-1, j-1] + get_alignment_delta(x, y)
            up   = dp[i-1, j]   + gap_penalty      # gap in s2
            left = dp[i, j-1]   + gap_penalty      # gap in s1

            # choose by min cost, then tie-order
            candidates = [(diag, rank[DIAG], DIAG),
                          (up,   rank[UP],   UP),
                          (left, rank[LEFT], LEFT)]
            best_cost, _, best_move = min(candidates)
            dp[i, j] = best_cost
            ptr[i, j] = best_move

    # Backtrack strictly along ptr to build aligned strings
    i, j = rows - 1, cols - 1
    s1_aln, s2_aln = [], []
    while i > 0 or j > 0:
        if i > 0 and j > 0:
            move = ptr[i, j]
        elif i > 0:
            move = UP
        else:
            move = LEFT

        if move == DIAG:
            s1_aln.append(s1[i-1]); s2_aln.append(s2[j-1])
            i -= 1; j -= 1
        elif move == UP:
            s1_aln.append(s1[i-1]); s2_aln.append(GAP_CHAR)  # gap in s2
            i -= 1
        else:  # LEFT
            s1_aln.append(GAP_CHAR); s2_aln.append(s2[j-1])  # gap in s1
            j -= 1

    s1_with_gaps = ''.join(reversed(s1_aln))
    s2_with_gaps = ''.join(reversed(s2_aln))
    opt_cost = dp[rows-1, cols-1]

    print(opt_cost)
    print(s1_with_gaps)
    print(s2_with_gaps)
    return s1_with_gaps, s2_with_gaps, opt_cost





if __name__ == "__main__":
    start_time = time.perf_counter()
    process = psutil.Process(os.getpid())

    input_path = sys.argv[1]
    input_data = read_file(input_path)

    # Determine output file name based on input file name
    base_name = os.path.basename(input_path)  # e.g., "in1.txt"
    file_num = ''.join(ch for ch in base_name if ch.isdigit())  # extract "1" or "6"
    output_path = os.path.join(os.path.dirname(input_path), f"out{file_num}.txt")

    # Generate strings from data
    seq = parse_string(input_data) 

    # Compute sequence alignment
    s1_with_gaps, s2_with_gaps, opt_cost = sequence_alignment(seq)

    # Save output to file
    with open(output_path, "w") as f:
        f.write(f"{opt_cost}\n")
        f.write(f"{s1_with_gaps}\n")
        f.write(f"{s2_with_gaps}\n")
        f.write(f"{(time.perf_counter() - start_time) * 1000:.3f}\n")  # ms
        f.write(f"{process.memory_info().rss / 1024:.2f}\n")  # KB

    # Track time/memory
    memory_kb = process.memory_info().rss / 1024
    elapsed_time_ms = (time.perf_counter() - start_time) * 1000

    print(f"Execution time: {elapsed_time_ms:.3f} ms")
    print(f"Memory usage: {memory_kb:.2f} KB")
    print(f"Output saved to {output_path}")



# py basic_3.py CSCI570_Project_Minimum_Jul_14\CSCI570_Project_Minimum_Jul_14\Datapoints\in1.txt
# py basic_3.py CSCI570_Project_Minimum_Jul_14\CSCI570_Project_Minimum_Jul_14\SampleTestCases\in1.txt