.PHONY: all test clean

all: test

# Test helpers write under TMPDIR, in one directory per make run; a passing
# run removes it, a failing one keeps it to inspect.
MAKE_PID := $(shell echo $$PPID)
test: export TMPDIR := $(CURDIR)/test-tmp/$(MAKE_PID)
test:
	rm -rf "$(TMPDIR)" && mkdir -p "$(TMPDIR)"
	morloc make -o test test.loc
	./test | tee test.out
	tail -n 1 test.out | grep -qx true
	rm -rf "$(TMPDIR)"
	rmdir "$(CURDIR)/test-tmp" 2>/dev/null || true

clean:
	rm -rf test test-build test.out test-tmp
