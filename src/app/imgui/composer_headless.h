// Command line export of a composer page (--composer-headless).
#ifndef EMWAVE_IMGUI_COMPOSER_HEADLESS_H
#define EMWAVE_IMGUI_COMPOSER_HEADLESS_H

#include "app_state.h"

HeadlessComposerOpts parse_headless_composer_args(int argc, char** argv);
/* Exports one page without opening the editor; returns true on success. */
bool run_headless_composer(UiSession& ui, const HeadlessComposerOpts& headless);

#endif
