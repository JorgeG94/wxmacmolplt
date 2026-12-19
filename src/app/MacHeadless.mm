/*
 * macOS-only helpers for running without a user, as in --golden-dump mode.
 */

#import <Foundation/Foundation.h>

/**
 * After an app crashes during launch, macOS asks on the next launch whether
 * to reopen its windows. That modal alert blocks a headless run forever, so
 * ignore saved window state. Registration-domain default: affects only this
 * process, nothing is written to the user's preferences.
 */
void MacIgnoreSavedWindowState(void) {
	@autoreleasepool {
		[[NSUserDefaults standardUserDefaults]
			registerDefaults:@{ @"ApplePersistenceIgnoreState": @YES }];
	}
}
