// Exact port of CPython heapq semantics used by TD2.LongOrfs --top:
//   - heapq.heappush (append + _siftdown)
//   - heapq.heappushpop (optimized: swap with heap[0] only when heap[0] < item)
//   - final sorted(heap, reverse=True, key=length) = STABLE sort by descending length
// Tuple comparison order: (cds_length, cds_header, orf_gene_seq), lexicographic.
// Replicating the exact heap-array layout matters because the final stable sort
// preserves the relative order of equal-length entries AS STORED IN THE HEAP.

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
pub struct CdsRecord {
    pub length: i64,
    pub header: String, // cds_header (includes '>')
    pub seq: String,
}

pub struct HeapqTop {
    heap: Vec<CdsRecord>,
    top: usize,
}

impl HeapqTop {
    pub fn new(top: usize) -> Self {
        HeapqTop {
            heap: Vec::new(),
            top,
        }
    }

    /// heapq._siftdown(heap, startpos, pos): bubble new item up towards root.
    fn siftdown(&mut self, startpos: usize, mut pos: usize) {
        let newitem = self.heap[pos].clone();
        while pos > startpos {
            let parentpos = (pos - 1) >> 1;
            if newitem < self.heap[parentpos] {
                self.heap[pos] = self.heap[parentpos].clone();
                pos = parentpos;
            } else {
                break;
            }
        }
        self.heap[pos] = newitem;
    }

    /// heapq._siftup(heap, pos): move item down to a leaf, then siftdown back.
    fn siftup(&mut self, pos: usize) {
        let endpos = self.heap.len();
        let startpos = pos;
        let newitem = self.heap[pos].clone();
        let mut pos = pos;
        let mut childpos = 2 * pos + 1;
        while childpos < endpos {
            let rightpos = childpos + 1;
            // heapq: `if rightpos < endpos and not heap[childpos] < heap[rightpos]`
            if rightpos < endpos && !(self.heap[childpos] < self.heap[rightpos]) {
                childpos = rightpos;
            }
            self.heap[pos] = self.heap[childpos].clone();
            pos = childpos;
            childpos = 2 * pos + 1;
        }
        self.heap[pos] = newitem;
        self.siftdown(startpos, pos);
    }

    /// TD2: if len(heap) < top { heappush } else { heappushpop }.
    pub fn offer(&mut self, item: CdsRecord) {
        if self.heap.len() < self.top {
            self.heap.push(item);
            self.siftdown(0, self.heap.len() - 1);
        } else if self.top > 0 {
            // heapq.heappushpop: if heap[0] < item { item, heap[0] = heap[0], item; _siftup(0) }
            // i.e. the smaller of (heap[0], item) is discarded.
            if self.heap[0] < item {
                self.heap[0] = item;
                self.siftup(0);
            }
            // else: item discarded, heap unchanged.
        }
    }

    /// sorted(heap, reverse=True, key=lambda x: x[0]): stable, descending length.
    pub fn into_sorted(self) -> Vec<CdsRecord> {
        let mut heap = self.heap;
        heap.sort_by(|a, b| b.length.cmp(&a.length)); // stable sort
        heap
    }

    pub fn len(&self) -> usize {
        self.heap.len()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(length: i64, name: &str) -> CdsRecord {
        CdsRecord {
            length,
            header: name.to_string(),
            seq: String::new(),
        }
    }

    fn run(items: Vec<(i64, &str)>, top: usize) -> Vec<(i64, String)> {
        let mut h = HeapqTop::new(top);
        for (len, name) in items {
            h.offer(rec(len, name));
        }
        h.into_sorted()
            .into_iter()
            .map(|r| (r.length, r.header))
            .collect()
    }

    #[test]
    fn equal_lengths_match_python_heapq() {
        // Python: items (100,A),(100,B),(100,C) top=2 -> heap [B,C], output [B,C]
        let out = run(vec![(100, "A"), (100, "B"), (100, "C")], 2);
        assert_eq!(out, vec![(100, "B".to_string()), (100, "C".to_string())]);
    }

    #[test]
    fn mixed_lengths_match_python_heapq() {
        // Python: (50,a),(300,b),(100,c),(300,d),(20,e),(300,f) top=3 -> [b,f,d]
        let out = run(
            vec![
                (50, "a"),
                (300, "b"),
                (100, "c"),
                (300, "d"),
                (20, "e"),
                (300, "f"),
            ],
            3,
        );
        assert_eq!(
            out,
            vec![
                (300, "b".to_string()),
                (300, "f".to_string()),
                (300, "d".to_string()),
            ]
        );
    }

    #[test]
    fn smaller_item_discarded_by_pushpop() {
        // Python: (100,a),(200,b),(10,c) top=2 -> [(200,b),(100,a)]
        let out = run(vec![(100, "a"), (200, "b"), (10, "c")], 2);
        assert_eq!(out, vec![(200, "b".to_string()), (100, "a".to_string())]);
    }

    #[test]
    fn shorter_heap_than_top_keeps_all() {
        let out = run(vec![(10, "x"), (30, "y"), (20, "z")], 5);
        assert_eq!(
            out,
            vec![
                (30, "y".to_string()),
                (20, "z".to_string()),
                (10, "x".to_string()),
            ]
        );
    }
}
