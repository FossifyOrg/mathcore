package org.fossify.exactmath;

import java.util.concurrent.CancellationException;

public final class EvaluationControl {
    private static final ThreadLocal<Long> deadline = new ThreadLocal<>();

    private EvaluationControl() {}

    public static void begin(long timeoutMillis) {
        deadline.set(System.nanoTime() + timeoutMillis * 1_000_000L);
    }

    public static void end() {
        deadline.remove();
    }

    public static void check() {
        if (Thread.currentThread().isInterrupted()) throw new CancellationException();
        Long limit = deadline.get();
        if (limit != null && System.nanoTime() - limit >= 0) throw new TimeoutException();
    }

    public static final class TimeoutException extends RuntimeException {}
}
