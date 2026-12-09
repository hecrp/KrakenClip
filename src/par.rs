//! Parallel helpers.

use rayon::prelude::*;

/// Map `items` in parallel and pass the results to `visit` in input order, a
/// batch of a few items per thread at a time. Unlike collecting every result
/// first, at most one batch of results is held at once, so memory stays
/// bounded however many inputs there are (reports of hundreds of samples).
///
/// The first error in input order is returned; later batches are not
/// mapped once a batch has failed.
pub(crate) fn for_each_in_order<I, T, E, M, V>(items: &[I], map: M, mut visit: V) -> Result<(), E>
where
    I: Sync,
    T: Send,
    E: Send,
    M: Fn(&I) -> Result<T, E> + Sync,
    V: FnMut(T) -> Result<(), E>,
{
    let batch = (rayon::current_num_threads() * 2).max(1);
    for chunk in items.chunks(batch) {
        let results: Vec<Result<T, E>> = chunk.par_iter().map(&map).collect();
        for result in results {
            visit(result?)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn visits_in_order_and_stops_at_the_first_error() {
        let items: Vec<u32> = (0..1000).collect();
        let mut seen = Vec::new();
        for_each_in_order(
            &items,
            |item| Ok::<_, ()>(item * 2),
            |value| {
                seen.push(value);
                Ok(())
            },
        )
        .unwrap();
        assert_eq!(seen, items.iter().map(|item| item * 2).collect::<Vec<_>>());

        let mut visited = 0;
        let result = for_each_in_order(
            &items,
            |&item| {
                if item == 500 || item == 700 {
                    Err(item)
                } else {
                    Ok(item)
                }
            },
            |_| {
                visited += 1;
                Ok(())
            },
        );
        assert_eq!(result, Err(500));
        assert_eq!(visited, 500);
    }
}
