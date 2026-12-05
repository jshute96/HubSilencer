CC ?= gcc
CFLAGS ?= -O3 -Wall -Wextra
LDFLAGS ?= -lm

PREFIX ?= $(HOME)/.local
BINDIR ?= $(PREFIX)/bin
LIBEXECDIR ?= $(PREFIX)/libexec/hubsilencer

.PHONY: all clean install uninstall

all: hubsilencer_core

hubsilencer_core: hubsilencer_core.c
	$(CC) $(CFLAGS) -o $@ $< $(LDFLAGS)

install: all
	install -Dm755 hubsilencer $(BINDIR)/hubsilencer
	install -Dm755 hubsilencer_core $(LIBEXECDIR)/hubsilencer_core

uninstall:
	rm -f $(BINDIR)/hubsilencer $(LIBEXECDIR)/hubsilencer_core
	-rmdir $(LIBEXECDIR) 2>/dev/null || true

clean:
	rm -f hubsilencer_core
