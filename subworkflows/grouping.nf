// Helper for groupTuple results. groupTuple collects items in the order the tasks finished; that order is part of the
// next task's hash, so -resume could re-run the task (and everything after it). Sort the grouped lists instead.

// row = [ key_1 .. key_nkeys, list_1, list_2, ... ] as groupTuple emits it. Returns the same row with every list put
// in the order of list number `by` (0 = the first list), sorted by file name or, for values, by their text: the
// lists stay aligned (item i of every list still belongs together).
def sortedGroup(row, nkeys, by) {
    def keys = row.take(nkeys)
    def lists = row.drop(nkeys)
    def ref = lists[by]
    def order = (0..<ref.size()).toList().sort { i -> ref[i] instanceof java.nio.file.Path ? ref[i].name : ref[i].toString() }
    return keys + lists.collect { l -> order.collect { i -> l[i] } }
}
