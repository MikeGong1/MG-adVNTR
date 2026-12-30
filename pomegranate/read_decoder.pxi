cdef extern from "read_cpu.h":
    int read_isa()
    void read_batch(int w, int m, int p, int length, int start, const int* codes,
                    const double* alphabet, const int* edge, const int* source,
                    const double* transition, const int* silent, double* work,
                    unsigned char* trace, int stride) nogil
    void read_emit(int isa, int p, int degree, const int* src, const double* trans,
                   const double* emit, const double* prev, double* nxt, int* path) nogil


# Count decoded sequences, including both orientations where requested.
# Incomplete batches still use the selected per-state emission kernel.
cdef unsigned long long decoded_individual = 0, decoded_four = 0, decoded_eight = 0


def decoder_counts():
    return (read_isa(), decoded_individual, decoded_four, decoded_eight)


cdef class ReadDecoder:
    """Read-only, single-thread workspace for a baked discrete VNTR matcher."""
    # Live models own their incoming CSR arrays. For a prepared reference,
    # NumPy owns the same arrays and the traceback only uses state names.
    cdef object storage
    cdef int* in_edge_count
    cdef int* in_transitions
    cdef double* in_transition_log_probabilities
    cdef int silent_start, start_index, end_index, finite, degree
    cdef list states
    cdef public bint discrete, multivariate
    cdef public list keymap
    cdef numpy.ndarray emitted, sources, weights, scores, traceback
    cdef public int isa, lanes
    cdef numpy.ndarray lut, batch_trace, batch_scores
    cdef numpy.ndarray batch_edge, batch_source, batch_weight, silent_offset
    cdef int trace_bytes

    def __init__(self, HiddenMarkovModel model):
        cdef int i, j, symbols, p = model.silent_start
        cdef void** dists = model.distributions_ptr
        cdef double* emit
        self.storage = model
        self.silent_start = p
        self.states = model.states
        self.start_index = model.start_index
        self.end_index = model.end_index
        self.finite = model.finite
        self.in_edge_count = model.in_edge_count
        self.in_transitions = model.in_transitions
        self.in_transition_log_probabilities = model.in_transition_log_probabilities
        self.keymap = model.keymap
        symbols = len(model.keymap[0])
        self.emitted = numpy.empty((symbols, p), dtype=numpy.float64)
        emit = <double*>self.emitted.data
        for i in range(p):
            for j in range(symbols):
                emit[j*p+i] = (<Model>dists[i])._log_probability(j) + model.state_weights[i]
        self._workspace()

    def record(self):
        """Serialize the actual ordered decoder inputs, without converting logs to probabilities."""
        cdef int m = len(self.states), e = self.in_edge_count[m]
        alphabet = ''.join(sorted(self.keymap[0], key=self.keymap[0].get))
        return (self.silent_start, self.start_index, self.end_index, self.finite, alphabet,
                b'\0'.join(s.name.encode('utf8') for s in self.states),
                (<char*>self.in_edge_count)[:(m+1)*sizeof(int)],
                (<char*>self.in_transitions)[:e*sizeof(int)],
                (<char*>self.in_transition_log_probabilities)[:e*sizeof(double)],
                self.emitted.tobytes())

    @staticmethod
    def from_record(row):
        """Restore the discrete read matcher, not a trainable graph or a pickle."""
        cdef ReadDecoder decoder = ReadDecoder.__new__(ReadDecoder)
        cdef numpy.ndarray edge, parent, weight
        p, start, end, finite, alphabet, names, counts, indices, trans, emit = row
        states = [State(None, name=s.decode('utf8')) for s in names.split(b'\0')]
        m = len(states)
        edge = numpy.frombuffer(counts, dtype=numpy.int32)
        parent = numpy.frombuffer(indices, dtype=numpy.int32)
        weight = numpy.frombuffer(trans, dtype=numpy.float64)
        # Native loops index these buffers without Cython bounds checks.
        if not (0 < p < m and p <= start < m and p <= end < m and len(edge) == m+1
                and edge[0] == 0 and edge[m] == len(parent) == len(weight)
                and numpy.all(edge[1:] >= edge[:m]) and numpy.all(parent >= 0)
                and numpy.all(parent < m) and len(set(alphabet)) == len(alphabet)):
            raise ValueError("Invalid reference matcher layout")
        decoder.storage = (edge, parent, weight)
        decoder.silent_start = p
        decoder.states = states
        decoder.start_index = start
        decoder.end_index = end
        decoder.finite = finite
        decoder.in_edge_count = <int*>edge.data
        decoder.in_transitions = <int*>parent.data
        decoder.in_transition_log_probabilities = <double*>weight.data
        decoder.keymap = [{ch:i for i,ch in enumerate(alphabet)}]
        decoder.emitted = numpy.frombuffer(emit, dtype=numpy.float64).reshape(len(alphabet),p)
        decoder._workspace()
        return decoder

    cdef void _workspace(self) except *:
        cdef int i, j, k, symbols = len(self.keymap[0]), p = self.silent_start, m = len(self.states)
        cdef int* source
        cdef double* trans
        cdef ReadDecoder model = self
        self.discrete = True
        self.multivariate = False
        self.isa = read_isa()
        if self.isa < 0:
            raise ValueError("Unsupported ADVNTR_CPU_ISA")
        self.degree = 0
        for i in range(p):
            self.degree = max(self.degree, model.in_edge_count[i+1] - model.in_edge_count[i])
        # Predecessor slot k of consecutive emitting states is contiguous.
        # Missing slots have score -inf and can never win the strict comparison.
        self.sources = numpy.zeros((self.degree, p), dtype=numpy.int32)
        self.weights = numpy.full((self.degree, p), -numpy.inf, dtype=numpy.float64)
        source = <int*>self.sources.data
        trans = <double*>self.weights.data
        for i in range(p):
            for j in range(model.in_edge_count[i], model.in_edge_count[i+1]):
                k = (j - model.in_edge_count[i]) * p + i
                source[k] = model.in_transitions[j]
                trans[k] = model.in_transition_log_probabilities[j]
        self.scores = numpy.empty((2, m), dtype=numpy.float64)
        self.traceback = numpy.empty((0, m), dtype=numpy.int32)

        self.lanes = self.isa // 64 if self.isa and symbols == 4 and model.finite else 1
        self.lut = numpy.ascontiguousarray(self.emitted.T)
        # Align the two alternating rows so a vector never straddles a cache line.
        self.batch_scores = numpy.empty(2 * m * self.lanes + 7, dtype=numpy.float64)
        if self.lanes > 1:
            self._plan_batch()

    cdef void _plan_batch(self) except *:
        # Freeze the two passes over silent predecessors once per model.
        # Never reorder within a pass or change the serialized CSR arrays.
        cdef int m = len(self.states), p = self.silent_start
        cdef int i, j, k, a, degree = self.degree
        cdef int size = self.in_edge_count[m]
        self.batch_edge = numpy.empty(m+1, dtype=numpy.int32)
        self.batch_source = numpy.empty(size, dtype=numpy.int32)
        self.batch_weight = numpy.empty(size, dtype=numpy.float64)
        self.silent_offset = numpy.empty(m, dtype=numpy.int32)
        cdef int* edge = <int*>self.batch_edge.data
        cdef int* source = <int*>self.batch_source.data
        cdef double* weight = <double*>self.batch_weight.data
        cdef int* silent = <int*>self.silent_offset.data
        for i in range(p+1):
            edge[i] = self.in_edge_count[i]
        k = edge[p]
        for j in range(k):
            source[j] = self.in_transitions[j]
            weight[j] = self.in_transition_log_probabilities[j]
        for i in range(p, m):
            for j in range(self.in_edge_count[i], self.in_edge_count[i+1]):
                a = self.in_transitions[j]
                if a < p:
                    source[k] = a
                    weight[k] = self.in_transition_log_probabilities[j]
                    k += 1
            silent[i] = k
            for j in range(self.in_edge_count[i], self.in_edge_count[i+1]):
                a = self.in_transitions[j]
                if p <= a < i:
                    source[k] = a
                    weight[k] = self.in_transition_log_probabilities[j]
                    k += 1
            edge[i+1] = k
            degree = max(degree, k-edge[i])
        # A local predecessor ordinal can encode exactly 256 alternatives
        # per byte. Wider graphs retain all ordinals with int32 storage.
        self.trace_bytes = 1 if degree <= 256 else 4
        self.batch_trace = numpy.empty((0, m, self.lanes), dtype=numpy.uint8 if self.trace_bytes == 1 else numpy.int32)

    def viterbi_many(self, sequences):
        """Return paths in input order. A batch shares a model, never a score."""
        global decoded_four, decoded_eight
        cdef int w = self.lanes
        cdef list result = []
        cdef int i = 0, end, n
        while i < len(sequences):
            n = len(sequences[i])
            end = i + 1
            while end < len(sequences) and end-i < w and len(sequences[end]) == n:
                end += 1
            # A short final group still has independent lanes. Single reads
            # keep the per-state kernel; inactive lanes never emit paths.
            if w > 1 and end-i > 1:
                result.extend(self._group(sequences[i:end], n, w))
                if w == 8:
                    decoded_eight += end-i
                else:
                    decoded_four += end-i
            else:
                for seq in sequences[i:end]:
                    result.append(self.viterbi(seq))
            i = end
        return result

    cdef list _group(self, list seqs, int n, int w):
        cdef ReadDecoder model = self
        cdef int p = model.silent_start, m = len(model.states)
        cdef int j, state, pos, parent
        cdef double value
        cdef list path, result = []
        cdef numpy.ndarray codes = numpy.empty((n, w), dtype=numpy.int32)
        cdef double* work
        cdef unsigned char* back
        cdef int* edge = <int*>self.batch_edge.data
        cdef int* source = <int*>self.batch_source.data
        cdef size_t at
        cdef int slot
        cdef int i
        cdef int* packed = <int*>codes.data
        cdef object symbol, sequence
        cdef dict mapping = model.keymap[0]
        # Batch decoders have a single four-symbol alphabet. Fill the interleaved
        # input directly, in read order, preserving the first invalid symbol.
        for j in range(len(seqs)):
            sequence = seqs[j]
            for i in range(n):
                symbol = sequence[i]
                try:
                    packed[i*w+j] = mapping[symbol]
                except KeyError:
                    raise ValueError("Symbol '{}' is not defined in a distribution".format(symbol))
        if len(seqs) < w:
            codes[:, len(seqs):] = 0
        if self.batch_trace.shape[0] < n+1:
            self.batch_trace = numpy.empty((n+1, m, w), dtype=self.batch_trace.dtype)
        work = <double*>(((<size_t>self.batch_scores.data) + 63) & ~(<size_t>63))
        back = <unsigned char*>self.batch_trace.data
        read_batch(w, m, p, n, model.start_index, <int*>codes.data, <double*>self.lut.data,
                   edge, source, <double*>self.batch_weight.data, <int*>self.silent_offset.data,
                   work, back, self.trace_bytes)
        for j in range(len(seqs)):
            state = model.end_index
            value = work[((n & 1)*m+state)*w+j]
            if value == NEGINF:
                result.append((value, None))
                continue
            pos = n
            path = []
            while pos != 0 or state != model.start_index:
                path.append((state, model.states[state]))
                at = ((<size_t>pos)*m+state)*w+j
                slot = back[at] if self.trace_bytes == 1 else (<int*>back)[at]
                parent = source[edge[state]+slot]
                if state < p:
                    pos -= 1
                state = parent
            path.append((state, model.states[state]))
            path.reverse()
            result.append((value, path))
        return result

    def viterbi(self, sequence):
        global decoded_individual
        cdef ReadDecoder model = self
        cdef int p = model.silent_start, m = len(model.states), n = len(sequence)
        cdef int i, l, k, a, b, pos, state
        cdef int* edge = model.in_edge_count
        cdef int* parent = model.in_transitions
        cdef double* weight = model.in_transition_log_probabilities
        cdef double* prev = <double*>self.scores.data
        cdef double* nxt = prev + m
        cdef double* tmp
        cdef double value, best
        cdef numpy.ndarray encoded = _check_input(sequence, model)
        cdef double* data = <double*>encoded.data
        cdef int* trace
        cdef int* row
        cdef list path = []
        decoded_individual += 1
        if self.traceback.shape[0] < n+1:
            self.traceback = numpy.empty((n+1, m), dtype=numpy.int32)
        trace = <int*>self.traceback.data
        for l in range(m):
            prev[l] = NEGINF
        prev[model.start_index] = 0
        for l in range(p, m):
            if l == model.start_index:
                continue
            for k in range(edge[l], edge[l+1]):
                a = parent[k]
                if p <= a < l:
                    value = prev[a] + weight[k]
                    if value > prev[l]:
                        prev[l] = value
                        trace[l] = a
        for i in range(n):
            row = trace + (i+1)*m
            read_emit(self.isa, p, self.degree, <int*>self.sources.data,
                      <double*>self.weights.data, <double*>self.emitted.data + (<int>data[i])*p,
                      prev, nxt, row)
            # Preserve the two original passes over silent states and the
            # predecessor order within each pass, including exact ties.
            for l in range(p, m):
                best = NEGINF
                for k in range(edge[l], edge[l+1]):
                    a = parent[k]
                    if a < p:
                        value = nxt[a] + weight[k]
                        if value > best:
                            best = value
                            row[l] = a
                nxt[l] = best
            for l in range(p, m):
                for k in range(edge[l], edge[l+1]):
                    a = parent[k]
                    if p <= a < l:
                        value = nxt[a] + weight[k]
                        if value > nxt[l]:
                            nxt[l] = value
                            row[l] = a
            tmp = prev
            prev = nxt
            nxt = tmp

        state = model.end_index
        best = prev[state]
        if not model.finite:
            best = NEGINF
            for l in range(m):
                if prev[l] > best:
                    best = prev[l]
                    state = l
        if best == NEGINF:
            return best, None
        pos = n
        while pos != 0 or state != model.start_index:
            path.append((state, model.states[state]))
            b = trace[pos*m + state]
            # Only a transition into an emitting state consumes a symbol.
            if state < p:
                pos -= 1
            state = b
        path.append((state, model.states[state]))
        path.reverse()
        return best, path
